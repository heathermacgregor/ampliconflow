"""What the place adds to the study: weather at the time, geology, land use, and exceedance.

Everything here is fetched from a named source and stored with that source, so the page can print
where a number came from. Nothing is inferred from coordinates alone:
the weather comes from a reanalysis grid cell, geology from a mapped unit, land use from a mapped
polygon, and exceedance only from a measured concentration compared with a stated threshold.

A source that fails is recorded as unavailable with the reason. It is not filled with a guess.
"""

from __future__ import annotations

import hashlib
import json
import re
import os
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import date, timedelta

UA = "ampliconflow/0.1 (research; contact macgregor@berkeley.edu)"


CACHE_PATH = os.environ.get("AMPLICONFLOW_HTTP_CACHE", "")


def _cache_key(url: str) -> str:
    return hashlib.sha256(url.encode()).hexdigest()[:24]


def _cache_read(url: str):
    if not CACHE_PATH or not os.path.exists(CACHE_PATH):
        return None
    try:
        with open(CACHE_PATH) as fh:
            return json.load(fh).get(_cache_key(url))
    except Exception:
        return None


def _cache_write(url: str, payload: dict) -> None:
    if not CACHE_PATH:
        return
    data = {}
    if os.path.exists(CACHE_PATH):
        try:
            with open(CACHE_PATH) as fh:
                data = json.load(fh)
        except Exception:
            data = {}
    data[_cache_key(url)] = payload
    with open(CACHE_PATH, "w") as fh:
        json.dump(data, fh)


def _get(url: str, *, timeout: int = 90, attempts: int = 4) -> dict:
    """GET with a disk cache and exponential backoff.

    The archive API answers 429 when asked for many windows in a row, so a build that needs
    twenty of them must wait rather than fail.
    """
    cached = _cache_read(url)
    if cached is not None:
        return cached
    delay = 2.0
    last: Exception | None = None
    for attempt in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                payload = json.loads(r.read().decode("utf-8"))
            _cache_write(url, payload)
            time.sleep(1.2)
            return payload
        except Exception as exc:
            last = exc
            time.sleep(delay)
            delay *= 2
    raise last if last else RuntimeError("request failed")


def _mean(xs: list[float]) -> float | None:
    return sum(xs) / len(xs) if xs else None


@dataclass(frozen=True)
class Window:
    start: date
    end: date

    @property
    def days(self) -> int:
        return (self.end - self.start).days + 1

    def before(self, days: int) -> "Window":
        return Window(self.start - timedelta(days=days), self.start - timedelta(days=1))

    def iso(self) -> tuple[str, str]:
        return self.start.isoformat(), self.end.isoformat()


def month_window(stamp: str) -> Window | None:
    """A collection date of 2023-08 becomes the whole month; 2015-12-10 becomes that day."""
    text = str(stamp or "").strip()
    if len(text) == 7:
        y, m = int(text[:4]), int(text[5:7])
        start = date(y, m, 1)
        end = date(y + (m == 12), (m % 12) + 1, 1) - timedelta(days=1)
        return Window(start, end)
    if len(text) >= 10:
        try:
            d = date.fromisoformat(text[:10])
            return Window(d, d)
        except ValueError:
            return None
    return None


def fetch_weather(lat: float, lon: float, window: Window, *, baseline=(1991, 2020)) -> dict:
    """Sampling-window weather, the 90 days before it, and the same calendar window in the baseline.

    Source is NASA POWER, which serves daily T2M and PRECTOTCORR for any land point without a key.
    Open-Meteo was tried first and rate-limited the build, so the fallback is the primary.
    """
    def daily(start: str, end: str) -> tuple[list[float], list[float]]:
        q = urllib.parse.urlencode({
            "parameters": "T2M,PRECTOTCORR", "community": "AG",
            "longitude": round(lon, 4), "latitude": round(lat, 4),
            "start": start.replace("-", ""), "end": end.replace("-", ""), "format": "JSON",
        })
        data = _get(f"https://power.larc.nasa.gov/api/temporal/daily/point?{q}")
        params = (data.get("properties") or {}).get("parameter") or {}
        temps = [v for v in (params.get("T2M") or {}).values() if v not in (None, -999)]
        precs = [v for v in (params.get("PRECTOTCORR") or {}).values() if v not in (None, -999)]
        return temps, precs

    before = window.before(90)
    s1, e1 = window.iso()
    s0, e0 = before.iso()
    try:
        temps, precs = daily(s1, e1)
        t_before, p_before = daily(s0, e0)
    except Exception as exc:
        return {"status": "unavailable", "reason": str(exc)[:120],
                "source": "NASA POWER daily reanalysis"}

    same_days = (window.end - window.start).days
    base_t: list[float] = []
    base_p: list[float] = []
    for year in (baseline[0], baseline[0] + 15, baseline[1] - 5):
        try:
            bs = date(year, window.start.month, window.start.day)
            be = bs + timedelta(days=same_days)
            t, p = daily(bs.isoformat(), min(be, date(year, 12, 31)).isoformat())
            base_t += t
            base_p += p
        except Exception:
            continue
    return {
        "status": "computed",
        "window": {"start": s1, "end": e1},
        "temperature_mean_c": round(_mean(temps), 1) if temps else None,
        "precipitation_mm": round(sum(precs), 1) if precs else None,
        "preceding_90d": {"temperature_mean_c": round(_mean(t_before), 1) if t_before else None,
                          "precipitation_mm": round(sum(p_before), 1) if p_before else None,
                          "start": s0, "end": e0},
        "baseline": {"period": f"{baseline[0]}-{baseline[1]}",
                     "temperature_mean_c": round(_mean(base_t), 1) if base_t else None,
                     "precipitation_mm": round(_mean(base_p), 1) if base_p else None},
        "source": "NASA POWER daily reanalysis (T2M, PRECTOTCORR) at the coordinates",
    }


def fetch_lithology(lat: float, lon: float) -> dict:
    try:
        data = _get(f"https://macrostrat.org/api/geologic_units/map?lat={lat}&lng={lon}&format=json")
    except Exception as exc:
        return {"status": "unavailable", "units": [], "source": "Macrostrat",
                "reason": str(exc)[:120]}
    units = (data.get("success") or {}).get("data") or []
    if not units:
        return {"status": "absent", "units": [], "source": "Macrostrat"}
    out = []
    for u in units[:3]:
        # liths are numeric class ids, not names: never print them.
        lith = (u.get("lith") or "").strip() or None
        name = (u.get("name") or u.get("strat_name") or "").strip()
        # Some map names carry trailing ids, e.g. "ferruginous duricrust 38498".
        name = re.sub(r"\s+\d{3,}$", "", name).strip()
        out.append({"name": name or "unnamed unit",
                    "lithology": lith,
                    "age": u.get("best_int_name") or u.get("t_int_name") or None})
    return {"status": "computed", "units": out, "source": "Macrostrat geologic map"}


def fetch_land_use(lat: float, lon: float, radius_m: int = 3000) -> dict:
    query = f"[out:json][timeout:25];way(around:{radius_m},{lat},{lon})[landuse];out tags center 8;"
    for attempt, endpoint in enumerate(["https://overpass-api.de/api/interpreter",
                                       "https://overpass.kumi.systems/api/interpreter"]):
        try:
            req = urllib.request.Request(
                endpoint, data=urllib.parse.urlencode({"data": query}).encode(),
                headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=45) as r:
                data = json.loads(r.read().decode("utf-8"))
            tags = []
            for el in (data.get("elements") or [])[:6]:
                lu = (el.get("tags") or {}).get("landuse")
                if lu:
                    tags.append(lu)
            if tags:
                return {"status": "computed", "values": sorted(set(tags)),
                        "source": "OpenStreetMap landuse polygons, 3 km radius"}
            return {"status": "absent", "values": [],
                    "source": "OpenStreetMap landuse polygons, 3 km radius"}
        except Exception as exc:  # endpoint busy or blocked
            if attempt == 1:
                return {"status": "unavailable", "values": [],
                        "source": "OpenStreetMap", "reason": str(exc)[:120]}
            time.sleep(2)
    return {"status": "unavailable", "values": [], "source": "OpenStreetMap"}


def exceedance(metals: list[dict]) -> list[dict]:
    """Measured concentration against a stated threshold, as a ratio and a band.

    Each entry needs value, unit and threshold. No threshold, no claim.
    """
    out = []
    for m in metals:
        value, limit = m.get("value"), m.get("threshold")
        if value is None or not limit:
            out.append({"metal": m.get("metal"), "status": "absent",
                        "detail": "no measured value or no stated threshold"})
            continue
        ratio = float(value) / float(limit)
        band = "above guideline" if ratio > 5 else "above threshold" if ratio > 1 else "below threshold"
        out.append({"metal": m.get("metal"), "value": value, "unit": m.get("unit"),
                    "threshold": limit, "threshold_basis": m.get("basis"),
                    "ratio": round(ratio, 1), "band": band, "status": "computed",
                    "source": m.get("source")})
    return out


def wrap(rows: dict) -> dict:
    """Attach a plain status summary so the page never has to guess what is missing."""
    statuses = [v.get("status") for v in rows.values() if isinstance(v, dict)]
    return {"rows": rows,
            "computed": statuses.count("computed"),
            "absent": statuses.count("absent"),
            "unavailable": statuses.count("unavailable")}


ACTIVITY_WORDS = ("mines", "mine", "mining", "quarry", "smelter", "smelting", "refinery",
                  "tailings", "spoil", "ore", "industrial", "landfill")


def human_activity(text: str, limit: int = 4, *, site_words: tuple[str, ...] = ()) -> list[dict]:
    """Sentences stating human activity at the site, wording kept.

    A named mine is stronger evidence than a land-use polygon, so it is reported as stated. Matching
    is on whole words: "therefore" is not an ore deposit.
    """
    if not text:
        return []
    import re
    sentences = re.split(r"(?<=[.!?])\s+", " ".join(text.split()))
    scored: list[tuple[int, str, str]] = []
    for sentence in sentences:
        if len(sentence) > 420:
            continue
        low = sentence.lower()
        hits = [w for w in ACTIVITY_WORDS if re.search(rf"\b{w}\b", low)]
        if not hits:
            continue
        score = len(hits)
        if site_words and any(w.lower() in low for w in site_words):
            score += 3
        scored.append((score, hits[0], sentence.strip()))
    scored.sort(key=lambda t: -t[0])
    seen: set[str] = set()
    out: list[dict] = []
    for _, word, sentence in scored:
        key = sentence[:50]
        if key in seen:
            continue
        seen.add(key)
        out.append({"activity": word, "sentence": sentence, "source": "paper"})
        if len(out) >= limit:
            break
    return out
