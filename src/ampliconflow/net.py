"""One retry policy for the archive HTTP calls.

A busy archive answers slowly. On 2026-09-17 a single `httpx.ReadTimeout` on the ENA XML
fetch killed a whole Lawrencium array task: twenty-four concurrent tasks pull metadata from
the same host, and one slow response ended a study that had done nothing wrong. The same
request almost always succeeds on the second or third try, so the retry is here instead of
in each caller.

Only the failures worth retrying are retried. A 404 is raised at once: it is an answer, and
asking again wastes the archive's time.
"""

from __future__ import annotations

import random
import time
from collections.abc import Callable

import httpx

# Transient by nature: a slow host, a dropped connection, a pool that ran dry.
TRANSIENT = (
    httpx.TimeoutException,
    httpx.ConnectError,
    httpx.ReadError,
    httpx.WriteError,
    httpx.RemoteProtocolError,
    httpx.NetworkError,
)

# An answer worth asking for again: the archive is overloaded or briefly broken, not gone.
RETRY_STATUS = frozenset({408, 425, 429, 500, 502, 503, 504})

ATTEMPTS = 5
BASE_DELAY = 1.0


def http_get(
    client: httpx.Client,
    url: str,
    params: dict | None = None,
    *,
    attempts: int = ATTEMPTS,
    base_delay: float = BASE_DELAY,
    sleep: Callable[[float], None] | None = None,
    jitter: Callable[[], float] | None = None,
) -> httpx.Response:
    """GET a URL, retrying the transient failures with a growing, jittered delay.

    Returns the response without raising for a retryable status it never escaped, and raises
    the last failure when the attempts run out. The jitter keeps twenty-four array tasks from
    retrying in lockstep and re-creating the overload they are retrying around.
    """
    pause = sleep or time.sleep
    roll = jitter or random.random
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            response = client.get(url, params=params)
        except TRANSIENT as error:
            last = error
        else:
            if response.status_code not in RETRY_STATUS:
                response.raise_for_status()
                return response
            last = httpx.HTTPStatusError(
                f"{response.status_code} from {url}",
                request=response.request,
                response=response,
            )
        if attempt < attempts:
            pause(base_delay * (2 ** (attempt - 1)) * (0.5 + roll() * 0.5))
    assert last is not None  # a loop with attempts >= 1 always sets it
    raise last
