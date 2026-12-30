#!/usr/bin/env python3
"""
cel_header_fingerprint.py — Pre-Download 8 KB Affymetrix CEL Header Fingerprinting Tool.

Parses Affymetrix CEL v3 (ASCII), v4 (Binary), and Command Console (Calvin) headers directly
from the opening 8,192 compressed bytes of `.CEL.gz` files over HTTPS byte-range requests
(`Range: bytes=0-8191`) or from local files, without downloading full probe intensity arrays.

License: MIT
"""
import argparse
import concurrent.futures
import csv
import gzip
import json
import re
import sys
import time
import urllib.request
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DUMMY_BARCODES = {
    "sample", "unknown", "none", "test", "default",
    "na", "null", "dummy", "anonymous", "anon",
}
DUMMY_UUIDS = {
    "00000000-0000-0000-0000-000000000000",
    "ffffffff-ffff-ffff-ffff-ffffffffffff",
}


def fetch_prefix_bytes(url: str, n_bytes: int = 8192, timeout: int = 20, max_retries: int = 3) -> bytes:
    """Fetch only the opening `n_bytes` of a remote `.CEL.gz` file via HTTP Range."""
    last_err: Optional[Exception] = None
    for attempt in range(max_retries):
        req = urllib.request.Request(
            url,
            headers={
                "Range": f"bytes=0-{n_bytes - 1}",
                "User-Agent": "CELHeaderFingerprint/1.0",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read(n_bytes)
                if len(data) >= 100 and data[:2] == b"\x1f\x8b":
                    return data
                raise ValueError(f"Unexpected gzip payload prefix (len={len(data)})")
        except Exception as exc:
            last_err = exc
            time.sleep(min(2.0 ** attempt, 8.0))
    raise RuntimeError(f"Failed Range fetch after {max_retries} attempts ({url}): {last_err}")


def is_accession_renamed(gsm: str, filename_or_url: str) -> bool:
    """Flag CEL filenames that collapse to the GSM accession (defeating filename-based checks)."""
    fname = filename_or_url.rsplit("/", 1)[-1]
    base = re.sub(r"\.(gz|bz2|zip)$", "", fname, flags=re.I)
    stripped = re.sub(rf"^{re.escape(gsm)}[_.-]?", "", base, flags=re.I)
    if re.fullmatch(r"(?:\.cel|cel|raw\.cel)?", stripped, flags=re.I):
        return True
    if stripped.lower() == base.lower() and base.lower().startswith(gsm.lower()):
        return True
    if re.fullmatch(rf"{re.escape(gsm)}(?:_?[A-Za-z0-9]{{0,2}})?\.cel", base, flags=re.I):
        return True
    return False


def extract_fingerprint_from_bytes(raw_bytes: bytes, is_gzipped: bool = True) -> Dict[str, object]:
    """Deterministically parse v3 ASCII, v4 Binary, or Calvin CC header prefixes."""
    if is_gzipped:
        try:
            data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(raw_bytes)
        except Exception as exc:
            return {"ok": 0, "err": str(exc)[:120]}
    else:
        data = raw_bytes

    if not data:
        return {"ok": 0, "err": "empty_decompressed_prefix"}

    magic = data[:4]
    dat_header = ""
    scan_ts = ""
    dat_barcode = ""
    grid_sig = ""
    scanner_sig = ""
    calvin_uuid = ""
    calvin_chip_barcode = ""
    calvin_scan_iso = ""
    fmt = "unknown"

    if data.startswith(b"[CEL]"):
        fmt = "v3_ASCII"
        txt = data.decode("latin1", errors="replace")
        m = re.search(r"DatHeader=([^\r\n]+)", txt)
        if m:
            dat_header = m.group(1).strip()
        mc = re.search(r"Cols=(\d+).*?Rows=(\d+)", txt, re.S)
        if mc:
            grid_sig = f"Cols={mc.group(1)}_Rows={mc.group(2)}"
    elif magic == b"\x40\x00\x00\x00":
        fmt = "v4_BINARY"
        txt = data.decode("latin1", errors="replace")
        m = re.search(r"DatHeader=([^\r\n\x00]+)", txt)
        if m:
            dat_header = m.group(1).strip()
        mc = re.search(r"Cols=(\d+).*?Rows=(\d+)", txt, re.S)
        if mc:
            grid_sig = f"Cols={mc.group(1)}_Rows={mc.group(2)}"
    elif data[:1] == b"\x3b":
        fmt = "Calvin_CC"
        txt_ascii = data.decode("latin1", errors="replace")
        u16_runs = [x.decode("utf-16-be") for x in re.findall(rb"(?:\x00[\x20-\x7e]){4,}", data)]
        for idx, s in enumerate(u16_runs):
            sl = s.lower()
            nxt = u16_runs[idx + 1] if idx + 1 < len(u16_runs) else ""
            if sl == "affymetrix-partial-dat-header" and nxt:
                dat_header = nxt.strip()
            elif sl == "affymetrix-dat-header" and nxt and not dat_header:
                dat_header = nxt.strip()
            elif sl == "affymetrix-scan-date" and nxt:
                miso = re.search(r"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z?)", nxt)
                if miso:
                    calvin_scan_iso = miso.group(1)
            elif sl == "affymetrix-array-id" and nxt:
                mu = re.search(r"([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12})", nxt, re.I)
                if mu:
                    calvin_uuid = mu.group(1).lower()
            elif sl == "affymetrix-array-barcode" and nxt:
                mbc = re.search(r"(@\d{10,})", nxt)
                if mbc:
                    calvin_chip_barcode = mbc.group(1)
        if not calvin_uuid:
            mu = re.search(
                r"affymetrix-calvin-array.{0,30}?([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12})",
                txt_ascii, re.I | re.S,
            )
            if not mu:
                mu = re.search(r"([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12})", txt_ascii, re.I)
            if mu:
                calvin_uuid = mu.group(1).lower()
    else:
        fmt = f"other_{magic.hex()}"

    # Strict 4-step DatHeader canonicalization
    dh_clean = ""
    if dat_header:
        dh_clean = re.sub(r"[\x00-\x1f]+", " ", dat_header)
        dh_clean = re.sub(r"\s+", " ", dh_clean).strip()
        dh_body = re.sub(r"^\[\d+\.\.\d+\]\s*", "", dh_clean)
        mts = re.search(r"\b(\d{2}/\d{2}/\d{2,4}\s+\d{2}:\d{2}:\d{2})\b", dh_body)
        if mts:
            scan_ts = mts.group(1)
            after_ts = dh_body[mts.end():].strip()
            ms = re.match(r"([A-Za-z0-9_-]+(?:\s+M\d+)?)", after_ts)
            if ms:
                scanner_sig = ms.group(1).strip()
        mb = re.match(r"([^:\r\n]*?):CLS=(\d+)\s+RWS=(\d+)", dh_body)
        if mb:
            dat_barcode = re.sub(r"\s+", " ", mb.group(1)).strip()
            grid_sig = f"CLS={mb.group(2)}_RWS={mb.group(3)}"
    if not scan_ts and calvin_scan_iso:
        scan_ts = calvin_scan_iso

    if calvin_uuid in DUMMY_UUIDS:
        calvin_uuid = ""

    bc_low = dat_barcode.strip().lower()
    ts_is_midnight_dummy = bool(re.search(r"00:00:00$", scan_ts)) and ("01/01/" in scan_ts or "VE=0" in dh_clean)
    is_anonymized = (
        (bc_low in DUMMY_BARCODES or bc_low == "")
        and (ts_is_midnight_dummy or not scan_ts)
        and not calvin_uuid
    )

    dat_key = ""
    scan_hw_key = ""
    fallback_no_serial = False
    if not is_anonymized and scan_ts and grid_sig and not ts_is_midnight_dummy:
        if dat_barcode and bc_low not in DUMMY_BARCODES:
            dat_key = f"DAT:{dat_barcode}|{grid_sig}|{scan_ts}"
        else:
            dat_key = f"DAT_NOBC:{grid_sig}|{scan_ts}|{scanner_sig}"
            if not scanner_sig:
                fallback_no_serial = True
        if scanner_sig:
            scan_hw_key = f"HWSCAN:{grid_sig}|{scan_ts}|{scanner_sig}"

    uuid_key = f"UUID:{calvin_uuid}" if calvin_uuid else ""

    if is_anonymized:
        fp_status = "anonymized_placeholder"
    elif dat_key or uuid_key:
        fp_status = "fallback_no_scanner_serial" if fallback_no_serial else "valid_hardware_fp"
    else:
        fp_status = "missing_hardware_fp"

    return {
        "ok": 1,
        "fmt": fmt,
        "fp_status": fp_status,
        "dat_header": dh_clean[:220],
        "dat_barcode": dat_barcode,
        "scan_ts": scan_ts,
        "grid_sig": grid_sig,
        "scanner_sig": scanner_sig,
        "calvin_uuid": calvin_uuid,
        "calvin_chip_barcode": calvin_chip_barcode,
        "dat_key": dat_key,
        "scan_hw_key": scan_hw_key,
        "uuid_key": uuid_key,
        "fp_key": dat_key or uuid_key,
    }


def cluster_fingerprints(records: List[Dict[str, str]]) -> Tuple[List[Dict[str, object]], List[Dict[str, object]]]:
    """Union-Find clustering across Tier-A (DAT/HWSCAN/UUID) and Tier-B fallback keys."""
    parent: Dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    key_to_gsms: Dict[str, List[str]] = defaultdict(list)
    by_gsm: Dict[str, Dict[str, str]] = {}
    for rec in records:
        g = rec["gsm"]
        by_gsm[g] = rec
        if rec.get("fp_status") not in ("valid_hardware_fp", "fallback_no_scanner_serial"):
            continue
        for kcol in ("dat_key", "scan_hw_key", "uuid_key"):
            kv = (rec.get(kcol) or "").strip()
            if kv:
                key_to_gsms[kv].append(g)

    for gsms in key_to_gsms.values():
        for i in range(1, len(gsms)):
            union(gsms[0], gsms[i])

    comps: Dict[str, List[str]] = defaultdict(list)
    for g in by_gsm:
        if g in parent:
            comps[find(g)].append(g)

    # Retain components spanning >= 2 distinct root_series
    multi_comps = []
    for gsms in comps.values():
        series_set = {by_gsm[g]["series"] for g in gsms}
        if len(series_set) >= 2:
            gsms_sorted = sorted(gsms)
            multi_comps.append((gsms_sorted, sorted(series_set)))
    multi_comps.sort(key=lambda x: (-len(x[0]), x[0][0]))

    clusters_out, pairs_out = [], []
    for idx, (gsms_s, series_s) in enumerate(multi_comps, 1):
        cid = f"ARR_{idx:04d}"
        clusters_out.append({
            "array_cluster_id": cid,
            "n_gsms": len(gsms_s),
            "n_series": len(series_s),
            "series_list": ";".join(series_s),
            "gsms": ";".join(gsms_s),
        })
        for i in range(len(gsms_s)):
            for j in range(i + 1, len(gsms_s)):
                r1, r2 = by_gsm[gsms_s[i]], by_gsm[gsms_s[j]]
                if r1["series"] == r2["series"]:
                    continue
                if r1["series"] > r2["series"]:
                    r1, r2 = r2, r1
                pairs_out.append({
                    "array_cluster_id": cid,
                    "series_1": r1["series"],
                    "gsm_1": r1["gsm"],
                    "series_2": r2["series"],
                    "gsm_2": r2["gsm"],
                    "fmt_1": r1.get("fmt", ""),
                    "fmt_2": r2.get("fmt", ""),
                })
    return clusters_out, pairs_out


def run_self_test() -> None:
    """Execute the 5 deterministic Table S2A parser test vectors offline."""
    v3_payload = gzip.compress(
        b"[CEL]\nVersion=3\n[HEADER]\nCols=712\nRows=712\n"
        b"DatHeader=[4..46122]  19893_AB01983865_17043:CLS=4733 RWS=4733 XIN=3 YIN=3 VE=17 2.0 04/15/03 13:34:24 HOMER  HG-U133A.1sq\n"
    )
    r1 = extract_fingerprint_from_bytes(v3_payload)
    assert r1["fmt"] == "v3_ASCII" and r1["fp_status"] == "valid_hardware_fp"
    assert r1["dat_key"] == "DAT:19893_AB01983865_17043|CLS=4733_RWS=4733|04/15/03 13:34:24"

    v4_payload = gzip.compress(
        b"\x40\x00\x00\x00\x04\x00\x00\x00Cols=712\nRows=712\n"
        b"DatHeader=[4..46122]  19893_AB01983865_17043:CLS=4733 RWS=4733 XIN=3 YIN=3 VE=17 2.0 04/15/03 13:34:24 HOMER  HG-U133A.1sq\x00"
    )
    r2 = extract_fingerprint_from_bytes(v4_payload)
    assert r2["fmt"] == "v4_BINARY" and r2["dat_key"] == r1["dat_key"]

    def u16(s: str) -> bytes:
        return s.encode("utf-16-be")

    calvin_payload = gzip.compress(
        b"\x3b\x01\x00\x00"
        + u16("affymetrix-array-id") + b"\x00\x00"
        + u16("5693fc61-f6e1-457f-b2e5-ec5b81fed624") + b"\x00\x00"
    )
    r3 = extract_fingerprint_from_bytes(calvin_payload)
    assert r3["fmt"] == "Calvin_CC" and r3["uuid_key"] == "UUID:5693fc61-f6e1-457f-b2e5-ec5b81fed624"

    edit_a = extract_fingerprint_from_bytes(gzip.compress(
        b"[CEL]\nVersion=3\n[HEADER]\nDatHeader=[0..65535] U133A_80-FL-226-FL390-PERU40_09_22_06:CLS=5400 RWS=5400 XIN=3 YIN=3 VE=17 2.0 09/22/06 11:40:54 50207270 M10\n"
    ))
    edit_b = extract_fingerprint_from_bytes(gzip.compress(
        b"[CEL]\nVersion=3\n[HEADER]\nDatHeader=[0..65535] U133A_80-FL-226-FL390-PERU49_09_22_06:CLS=5400 RWS=5400 XIN=3 YIN=3 VE=17 2.0 09/22/06 11:40:54 50207270 M10\n"
    ))
    assert edit_a["dat_key"] != edit_b["dat_key"]
    assert edit_a["scan_hw_key"] == edit_b["scan_hw_key"] == "HWSCAN:CLS=5400_RWS=5400|09/22/06 11:40:54|50207270 M10"

    anon_payload = gzip.compress(
        b"\x40\x00\x00\x00DatHeader=[0..65535] Sample:CLS=8621 RWS=8621 XIN=0 YIN=0 VE=0 0 01/01/21 00:00:00\x00"
    )
    r5 = extract_fingerprint_from_bytes(anon_payload)
    assert r5["fp_status"] == "anonymized_placeholder" and r5["fp_key"] == ""

    # Verify Union-Find rescues manual barcode edit across two series
    clusters, pairs = cluster_fingerprints([
        {"series": "GSE20271", "gsm": "GSM508147", **edit_a},
        {"series": "GSE25066", "gsm": "GSM615798", **edit_b},
        {"series": "GSE231629", "gsm": "GSM7294844", **r5},
    ])
    assert len(clusters) == 1 and len(pairs) == 1
    assert is_accession_renamed("GSM358341", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM358nnn/GSM358341/suppl/GSM358341.CEL.gz")
    print("SELF-TEST PASSED: all 5 Table S2A parser vectors, HWSCAN rescue, placeholder isolation, and Union-Find clustering verified.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Pre-download 8 KB Affymetrix CEL header fingerprinting CLI.")
    parser.add_argument("--self-test", action="store_true", help="Run built-in 5-vector offline unit tests.")
    parser.add_argument("--manifest", type=Path, help="Input TSV with columns: series, gsm, url_or_path")
    parser.add_argument("--out-prefix", type=Path, help="Output prefix for fingerprints/clusters/pairs TSVs.")
    parser.add_argument("--workers", type=int, default=4, help="Max concurrent Range workers (default: 4).")
    parser.add_argument("--range-bytes", type=int, default=8192, help="Initial HTTP byte-range prefix (default: 8192).")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    if not args.manifest or not args.out_prefix:
        parser.error("Provide --self-test or both --manifest and --out-prefix.")

    rows = list(csv.DictReader(args.manifest.open(encoding="utf-8"), delimiter="\t"))

    def process_row(r: Dict[str, str]) -> Dict[str, object]:
        src = r["url_or_path"]
        if src.startswith(("http://", "https://")):
            raw = fetch_prefix_bytes(src, n_bytes=args.range_bytes)
            fp = extract_fingerprint_from_bytes(raw, is_gzipped=True)
        else:
            p = Path(src)
            raw = p.read_bytes()[: args.range_bytes]
            fp = extract_fingerprint_from_bytes(raw, is_gzipped=(raw[:2] == b"\x1f\x8b"))
        return {
            "series": r["series"],
            "gsm": r["gsm"],
            "is_renamed": int(is_accession_renamed(r["gsm"], src)),
            **fp,
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, min(args.workers, 8))) as ex:
        fp_rows = list(ex.map(process_row, rows))

    clusters, pairs = cluster_fingerprints(fp_rows)
    for suffix, data_rows in [
        ("_fingerprints.tsv", fp_rows),
        ("_clusters.tsv", clusters),
        ("_pairs.tsv", pairs),
    ]:
        out_p = Path(f"{args.out_prefix}{suffix}")
        out_p.parent.mkdir(parents=True, exist_ok=True)
        if data_rows:
            with out_p.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(data_rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(data_rows)
    print(f"Processed {len(fp_rows)} CELs -> {len(clusters)} cross-series clusters ({len(pairs)} pairs).")


if __name__ == "__main__":
    main()
