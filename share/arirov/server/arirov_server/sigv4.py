"""AWS Signature Version 4, as S3 and Garage take it: enough to sign the store's few requests
(PUT, GET, HEAD and DELETE of one object) without an SDK.

``sign()`` returns the headers to send: ``x-amz-date`` and ``Authorization``, beside the ones it
was given, which it signs (with ``host``).
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import hmac
from urllib.parse import quote, urlsplit

EMPTY_SHA256 = hashlib.sha256(b"").hexdigest()
UNSIGNED = "UNSIGNED-PAYLOAD"


def _hmac(key: bytes, text: str) -> bytes:
    return hmac.new(key, text.encode("utf-8"), hashlib.sha256).digest()


def _canonical_query(query: str) -> str:
    pairs = []
    for part in query.split("&") if query else []:
        k, _, v = part.partition("=")
        pairs.append((quote(k, safe="-_.~"), quote(v, safe="-_.~")))
    return "&".join(f"{k}={v}" for k, v in sorted(pairs))


def sign(method: str, url: str, headers: dict, *, access_key: str, secret_key: str, region: str,
         payload_hash: str, service: str = "s3", now: _dt.datetime | None = None) -> dict:
    """The request's headers, signed: ``headers`` (whose values are sent as given) plus ``host``,
    ``x-amz-date`` and ``Authorization``. ``url``'s path is already encoded as it will be sent.
    ``payload_hash`` is the body's SHA-256 in hex, or ``UNSIGNED-PAYLOAD``."""
    now = now or _dt.datetime.now(_dt.timezone.utc)
    amz_date = now.strftime("%Y%m%dT%H%M%SZ")
    day = amz_date[:8]
    parts = urlsplit(url)
    out = {k.lower(): str(v).strip() for k, v in headers.items()}
    out["host"] = parts.netloc
    out["x-amz-date"] = amz_date
    names = sorted(out)
    canonical = "\n".join([
        method.upper(),
        parts.path or "/",
        _canonical_query(parts.query),
        "".join(f"{n}:{' '.join(out[n].split())}\n" for n in names),
        ";".join(names),
        payload_hash,
    ])
    scope = f"{day}/{region}/{service}/aws4_request"
    to_sign = "\n".join(["AWS4-HMAC-SHA256", amz_date, scope,
                         hashlib.sha256(canonical.encode("utf-8")).hexdigest()])
    key = _hmac(_hmac(_hmac(_hmac(("AWS4" + secret_key).encode("utf-8"), day), region), service),
                "aws4_request")
    signature = hmac.new(key, to_sign.encode("utf-8"), hashlib.sha256).hexdigest()
    out["authorization"] = (f"AWS4-HMAC-SHA256 Credential={access_key}/{scope}, "
                            f"SignedHeaders={';'.join(names)}, Signature={signature}")
    return out
