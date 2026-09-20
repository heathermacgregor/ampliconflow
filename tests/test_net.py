"""Tests for the archive retry policy (net.http_get)."""

from __future__ import annotations

import httpx
import pytest

from ampliconflow.net import http_get


def client_with(handler) -> httpx.Client:
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_a_read_timeout_is_retried_and_the_study_survives():
    calls = []

    def handler(request):
        calls.append(request.url)
        if len(calls) < 3:
            raise httpx.ReadTimeout("read timed out")
        return httpx.Response(200, text="ok")

    response = http_get(
        client_with(handler),
        "https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB1",
        sleep=lambda _seconds: None,
    )
    assert response.text == "ok"
    assert len(calls) == 3


def test_a_503_is_retried():
    calls = []

    def handler(request):
        calls.append(1)
        if len(calls) == 1:
            return httpx.Response(503, text="busy")
        return httpx.Response(200, text="ok")

    response = http_get(client_with(handler), "https://example.org/x", sleep=lambda _s: None)
    assert response.status_code == 200
    assert len(calls) == 2


def test_a_404_is_an_answer_and_is_not_retried():
    calls = []

    def handler(request):
        calls.append(1)
        return httpx.Response(404, text="not found")

    with pytest.raises(httpx.HTTPStatusError):
        http_get(client_with(handler), "https://example.org/x", sleep=lambda _s: None)
    assert len(calls) == 1


def test_the_attempts_are_bounded_and_the_last_failure_is_raised():
    calls = []

    def handler(request):
        calls.append(1)
        raise httpx.ConnectError("no route")

    with pytest.raises(httpx.ConnectError):
        http_get(client_with(handler), "https://example.org/x", attempts=3, sleep=lambda _s: None)
    assert len(calls) == 3


def test_the_delay_grows_and_is_jittered():
    delays = []

    def handler(request):
        raise httpx.ReadTimeout("slow")

    with pytest.raises(httpx.ReadTimeout):
        http_get(
            client_with(handler),
            "https://example.org/x",
            attempts=4,
            base_delay=1.0,
            sleep=delays.append,
            jitter=lambda: 1.0,  # the top of the jitter band, so the growth is exact
        )
    assert delays == [1.0, 2.0, 4.0]
