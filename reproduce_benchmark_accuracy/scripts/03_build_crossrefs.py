#!/usr/bin/env python3
"""Build verified RefSeq -> Ensembl (ENST/ENSP) and RefSeq -> UniProt cross-references
for the 176 GRCh38 discordant RefSeq transcripts.

Sources (all live, official):
  1. NCBI gene2ensembl.gz (official NCBI RefSeq <-> Ensembl transcript/protein mapping)
  2. Ensembl REST API (/xrefs/symbol & /xrefs/name & /lookup/id & /sequence/id)
  3. UniProt REST ID-mapping API (RefSeq_Protein -> UniProtKB, plus Ensembl_PRO fallback)

Outputs:
  work/crossrefs.tsv         One row per discordant RefSeq transcript with matched
                             ENST/ENSP, UniProt accession, match method, and protein
                             sequence identity flags.
  work/ensembl_seqs.json     Ensembl protein sequences for matched ENSPs.
  work/uniprot_coords.json   Raw UniProt Proteins API /coordinates/{acc} JSONs.
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work"
DATA = ROOT / "data"

GENE2ENSEMBL_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz"
ENSEMBL_REST = "https://rest.ensembl.org"
UNIPROT_REST = "https://rest.uniprot.org"
EBI_COORDS = "https://www.ebi.ac.uk/proteins/api/coordinates"


def http_json(url: str, data: bytes | None = None, headers: dict | None = None,
              retries: int = 4, timeout: int = 45):
    hdrs = {"Accept": "application/json", "User-Agent": "fastCDS-benchmark/2.5"}
    if headers:
        hdrs.update(headers)
    backoff = 1.0
    for attempt in range(retries):
        req = urllib.request.Request(url, data=data, headers=hdrs)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 429:
                ra = e.headers.get("Retry-After")
                time.sleep(float(ra) if ra else backoff)
                backoff *= 2
                continue
            if e.code in (400, 404):
                return None
            if attempt == retries - 1:
                return None
            time.sleep(backoff)
            backoff *= 2
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
            if attempt == retries - 1:
                return None
            time.sleep(backoff)
            backoff *= 2
    return None


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def download_gene2ensembl(dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 1_000_000:
        print(f"Using cached {dest}")
        return
    print(f"Downloading {GENE2ENSEMBL_URL} -> {dest} ...")
    dest.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve(GENE2ENSEMBL_URL, dest)
    print(f"Downloaded {dest.stat().st_size / 1e6:.1f} MB")


def parse_gene2ensembl(path: Path, need_nm: set[str], need_np: set[str]):
    """Parse human (tax_id=9606) rows matching our NM/NP bases or versions."""
    by_nm_ver: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    by_nm_base: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    by_np_ver: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    by_np_base: dict[str, list[tuple[str, str, str]]] = defaultdict(list)

    need_nm_base = {x.split(".")[0] for x in need_nm}
    need_np_base = {x.split(".")[0] for x in need_np}

    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.startswith("9606\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            # tax_id, GeneID, Ensembl_gene, RNA_nuc_acc.ver, Ensembl_rna, prot_acc.ver, Ensembl_prot
            ensg, nm, enst, np_id, ensp = parts[2], parts[3], parts[4], parts[5], parts[6]
            nm_b = nm.split(".")[0]
            np_b = np_id.split(".")[0]
            if nm in need_nm:
                by_nm_ver[nm].append((ensg, enst, ensp))
            if nm_b in need_nm_base:
                by_nm_base[nm_b].append((ensg, enst, ensp))
            if np_id in need_np:
                by_np_ver[np_id].append((ensg, enst, ensp))
            if np_b in need_np_base:
                by_np_base[np_b].append((ensg, enst, ensp))
    return by_nm_ver, by_nm_base, by_np_ver, by_np_base


def ensembl_xref_lookup(acc: str) -> list[str]:
    """Query Ensembl REST /xrefs/name and /xrefs/symbol for a RefSeq NM/NP base ID."""
    base = acc.split(".")[0]
    found: list[str] = []
    for endpoint in ("xrefs/name", "xrefs/symbol"):
        url = f"{ENSEMBL_REST}/{endpoint}/homo_sapiens/{urllib.parse.quote(base)}?content-type=application/json"
        res = http_json(url)
        time.sleep(0.08)
        if isinstance(res, list):
            for item in res:
                eid = item.get("id", "")
                if eid.startswith(("ENST", "ENSP")) and eid not in found:
                    found.append(eid)
        if found:
            break
    return found


def resolve_enst_ensp(eids: list[str]) -> list[tuple[str, str, str]]:
    """Use Ensembl REST POST /lookup/id (expand=1) to resolve ENST/ENSP to (ENSG, ENST, ENSP)."""
    out: list[tuple[str, str, str]] = []
    clean = sorted({x.split(".")[0] for x in eids if x and x != "-"})
    if not clean:
        return out
    for i in range(0, len(clean), 100):
        chunk = clean[i : i + 100]
        payload = json.dumps({"ids": chunk}).encode("utf-8")
        res = http_json(
            f"{ENSEMBL_REST}/lookup/id?expand=1",
            data=payload,
            headers={"Content-Type": "application/json"},
        )
        time.sleep(0.1)
        if not isinstance(res, dict):
            continue
        for eid, info in res.items():
            if not isinstance(info, dict):
                continue
            otype = info.get("object_type")
            if otype == "Transcript":
                tr = info.get("Translation") or {}
                ensp = tr.get("id", "")
                ensg = info.get("Parent", "")
                if ensp:
                    out.append((ensg, info.get("id", eid), ensp))
            elif otype == "Translation":
                enst = info.get("Parent", "")
                ensp = info.get("id", eid)
                out.append(("", enst, ensp))
    return out


def fetch_ensembl_protein_seqs(ensps: list[str]) -> dict[str, str]:
    """Batch-fetch protein sequences for ENSP IDs via Ensembl REST POST /sequence/id."""
    seqs: dict[str, str] = {}
    clean = sorted({x.split(".")[0] for x in ensps if x and x.startswith("ENSP")})
    for i in range(0, len(clean), 45):
        chunk = clean[i : i + 45]
        payload = json.dumps({"ids": chunk}).encode("utf-8")
        res = http_json(
            f"{ENSEMBL_REST}/sequence/id?type=protein",
            data=payload,
            headers={"Content-Type": "application/json"},
        )
        time.sleep(0.12)
        if isinstance(res, list):
            for item in res:
                if isinstance(item, dict) and item.get("id") and item.get("seq"):
                    seqs[item["id"].split(".")[0]] = item["seq"]
    return seqs


def run_uniprot_idmapping(ids: list[str], from_db: str) -> dict[str, list[dict]]:
    """Submit a UniProt ID mapping job from RefSeq_Protein or Ensembl_Protein to UniProtKB."""
    if not ids:
        return {}
    form = urllib.parse.urlencode({
        "from": from_db,
        "to": "UniProtKB",
        "ids": ",".join(ids),
    }).encode("utf-8")
    resp = http_json(
        f"{UNIPROT_REST}/idmapping/run",
        data=form,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
    )
    if not resp or "jobId" not in resp:
        print(f"WARNING: UniProt idmapping ({from_db}) failed to submit: {resp}", file=sys.stderr)
        return {}
    job_id = resp["jobId"]
    # Poll status
    for _ in range(60):
        st = http_json(f"{UNIPROT_REST}/idmapping/status/{job_id}")
        if not st:
            time.sleep(2)
            continue
        if st.get("jobStatus") in ("RUNNING", "NEW"):
            time.sleep(2)
            continue
        break
    # Fetch results (paginated)
    mapping: dict[str, list[dict]] = defaultdict(list)
    url = f"{UNIPROT_REST}/idmapping/uniprotkb/results/{job_id}?size=500&format=json"
    while url:
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "fastCDS-benchmark/2.5"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.loads(r.read().decode("utf-8"))
                link = r.headers.get("Link", "")
        except Exception as e:
            print(f"WARNING: UniProt results fetch error: {e}", file=sys.stderr)
            break
        for item in data.get("results", []):
            src = item.get("from", "")
            to = item.get("to", {})
            acc = to.get("primaryAccession", "")
            reviewed = to.get("entryType", "") == "UniProtKB reviewed (Swiss-Prot)"
            seq = (to.get("sequence") or {}).get("value", "")
            taxon = (to.get("organism") or {}).get("taxonId")
            if taxon == 9606 and acc:
                mapping[src].append({
                    "accession": acc,
                    "reviewed": reviewed,
                    "seq": seq,
                    "entry_type": to.get("entryType", ""),
                })
        # Parse next link if present
        next_url = None
        if 'rel="next"' in link:
            for part in link.split(","):
                if 'rel="next"' in part:
                    next_url = part.split(";")[0].strip().strip("<>")
        url = next_url
    return mapping


def main() -> None:
    tx_rows = list(csv.DictReader(open(WORK / "discordant_transcripts.tsv"), delimiter="\t"))
    prot_seqs = load_fasta(WORK / "discordant_proteins.faa")
    need_nm = {r["transcript_id"] for r in tx_rows}
    need_np = {r["protein_id"] for r in tx_rows}

    # 1. NCBI gene2ensembl
    g2e_path = DATA / "gene2ensembl.gz"
    download_gene2ensembl(g2e_path)
    by_nm_v, by_nm_b, by_np_v, by_np_b = parse_gene2ensembl(g2e_path, need_nm, need_np)

    # Collect candidate ENSPs per transcript
    cand_ensembl: dict[str, list[tuple[str, str, str, str]]] = {}  # tid -> [(ensg, enst, ensp, source)]
    missing_for_rest: list[dict] = []
    for r in tx_rows:
        tid, pid = r["transcript_id"], r["protein_id"]
        cands: list[tuple[str, str, str, str]] = []
        seen = set()
        for src, lst in [
            ("gene2ensembl_nm_exact", by_nm_v.get(tid, [])),
            ("gene2ensembl_np_exact", by_np_v.get(pid, [])),
            ("gene2ensembl_nm_base", by_nm_b.get(tid.split(".")[0], [])),
            ("gene2ensembl_np_base", by_np_b.get(pid.split(".")[0], [])),
        ]:
            for ensg, enst, ensp in lst:
                if ensp and ensp != "-" and ensp.split(".")[0] not in seen:
                    seen.add(ensp.split(".")[0])
                    cands.append((ensg, enst, ensp, src))
        cand_ensembl[tid] = cands
        if not cands:
            missing_for_rest.append(r)

    print(f"gene2ensembl matched {len(tx_rows) - len(missing_for_rest)} / {len(tx_rows)} transcripts; "
          f"querying Ensembl REST xrefs for remaining {len(missing_for_rest)} ...")

    # Fallback via Ensembl REST xrefs for any missing transcripts
    raw_rest_eids: dict[str, list[str]] = {}
    all_rest_eids: list[str] = []
    for r in missing_for_rest:
        tid, pid = r["transcript_id"], r["protein_id"]
        eids = ensembl_xref_lookup(tid)
        if not eids:
            eids = ensembl_xref_lookup(pid)
        raw_rest_eids[tid] = eids
        all_rest_eids.extend(eids)

    resolved_rest = resolve_enst_ensp(all_rest_eids)
    # Index resolved by both ENST and ENSP base
    res_by_id: dict[str, tuple[str, str, str]] = {}
    for ensg, enst, ensp in resolved_rest:
        if enst:
            res_by_id[enst.split(".")[0]] = (ensg, enst, ensp)
        if ensp:
            res_by_id[ensp.split(".")[0]] = (ensg, enst, ensp)

    for r in missing_for_rest:
        tid = r["transcript_id"]
        seen = set()
        for eid in raw_rest_eids.get(tid, []):
            tup = res_by_id.get(eid.split(".")[0])
            if tup and tup[2] and tup[2].split(".")[0] not in seen:
                seen.add(tup[2].split(".")[0])
                cand_ensembl[tid].append((tup[0], tup[1], tup[2], "ensembl_rest_xref"))

    # Fetch protein sequences for all candidate ENSPs to pick best match & record identity
    all_ensps = [c[2] for lst in cand_ensembl.values() for c in lst]
    print(f"Fetching Ensembl protein sequences for {len({x.split('.')[0] for x in all_ensps})} candidate ENSPs ...")
    ens_seqs = fetch_ensembl_protein_seqs(all_ensps)
    with open(WORK / "ensembl_seqs.json", "w") as f:
        json.dump(ens_seqs, f)

    # Pick best Ensembl candidate per RefSeq transcript:
    # priority: (1) exact protein sequence match, (2) closest length, (3) source priority
    src_rank = {
        "gene2ensembl_nm_exact": 0,
        "gene2ensembl_np_exact": 1,
        "gene2ensembl_nm_base": 2,
        "gene2ensembl_np_base": 3,
        "ensembl_rest_xref": 4,
    }
    best_ens: dict[str, dict] = {}
    for r in tx_rows:
        tid, pid = r["transcript_id"], r["protein_id"]
        ref_seq = prot_seqs[pid]
        cands = cand_ensembl[tid]
        if not cands:
            best_ens[tid] = {
                "ensg": "", "enst": "", "ensp": "", "ensp_base": "",
                "ens_source": "none", "ens_len": 0, "ens_seq_identical": 0,
            }
            continue

        def score(c):
            ensg, enst, ensp, src = c
            eb = ensp.split(".")[0]
            eseq = ens_seqs.get(eb, "")
            exact = 0 if (eseq and eseq == ref_seq) else 1
            ldiff = abs(len(eseq) - len(ref_seq)) if eseq else 999999
            return (exact, ldiff, src_rank.get(src, 9), eb)

        ensg, enst, ensp, src = min(cands, key=score)
        eb = ensp.split(".")[0]
        eseq = ens_seqs.get(eb, "")
        best_ens[tid] = {
            "ensg": ensg,
            "enst": enst,
            "ensp": ensp,
            "ensp_base": eb,
            "ens_source": src,
            "ens_len": len(eseq),
            "ens_seq_identical": 1 if (eseq and eseq == ref_seq) else 0,
        }

    # 2. UniProt ID mapping: RefSeq_Protein (versioned & unversioned) + Ensembl_Protein fallback
    print("Querying UniProt ID mapping API (RefSeq_Protein -> UniProtKB) ...")
    np_ver_list = sorted(need_np)
    np_base_list = sorted({x.split(".")[0] for x in need_np})
    up_by_np_ver = run_uniprot_idmapping(np_ver_list, "RefSeq_Protein")
    up_by_np_base = run_uniprot_idmapping(np_base_list, "RefSeq_Protein")
    ens_base_list = sorted({v["ensp_base"] for v in best_ens.values() if v["ensp_base"]})
    print(f"Querying UniProt ID mapping API (Ensembl_Protein -> UniProtKB for {len(ens_base_list)} ENSPs) ...")
    up_by_ensp = run_uniprot_idmapping(ens_base_list, "Ensembl_Protein")

    best_up: dict[str, dict] = {}
    unique_up_accs: set[str] = set()
    for r in tx_rows:
        tid, pid = r["transcript_id"], r["protein_id"]
        ref_seq = prot_seqs[pid]
        eb = best_ens[tid]["ensp_base"]
        cands_up: list[tuple[dict, str]] = []
        seen_acc = set()
        for src, lst in [
            ("uniprot_refseq_ver", up_by_np_ver.get(pid, [])),
            ("uniprot_refseq_base", up_by_np_base.get(pid.split(".")[0], [])),
            ("uniprot_ensembl_pro", up_by_ensp.get(eb, []) if eb else []),
        ]:
            for item in lst:
                if item["accession"] not in seen_acc:
                    seen_acc.add(item["accession"])
                    cands_up.append((item, src))
        if not cands_up:
            best_up[tid] = {
                "uniprot_acc": "", "uniprot_reviewed": 0,
                "uniprot_source": "none", "uniprot_len": 0, "uniprot_seq_identical": 0,
            }
            continue

        def up_score(pair):
            item, src = pair
            seq = item["seq"]
            exact = 0 if (seq and seq == ref_seq) else 1
            rev = 0 if item["reviewed"] else 1
            ldiff = abs(len(seq) - len(ref_seq)) if seq else 999999
            return (exact, rev, ldiff, item["accession"])

        item, src = min(cands_up, key=up_score)
        unique_up_accs.add(item["accession"])
        best_up[tid] = {
            "uniprot_acc": item["accession"],
            "uniprot_reviewed": 1 if item["reviewed"] else 0,
            "uniprot_source": src,
            "uniprot_len": len(item["seq"]),
            "uniprot_seq_identical": 1 if (item["seq"] and item["seq"] == ref_seq) else 0,
        }

    # 3. Write crossrefs.tsv
    out_path = WORK / "crossrefs.tsv"
    fields = [
        "transcript_id", "protein_id", "gene_symbol", "type", "contig", "chrom", "strand",
        "refseq_len", "ensg", "enst", "ensp", "ensp_base", "ens_source", "ens_len", "ens_seq_identical",
        "uniprot_acc", "uniprot_reviewed", "uniprot_source", "uniprot_len", "uniprot_seq_identical",
    ]
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in tx_rows:
            tid, pid = r["transcript_id"], r["protein_id"]
            row = {
                "transcript_id": tid,
                "protein_id": pid,
                "gene_symbol": r["gene_symbol"],
                "type": r["type"],
                "contig": r["contig"],
                "chrom": r["chrom"],
                "strand": r["strand"],
                "refseq_len": len(prot_seqs[pid]),
            }
            row.update(best_ens[tid])
            row.update(best_up[tid])
            w.writerow(row)

    n_ens = sum(1 for v in best_ens.values() if v["ensp_base"])
    n_ens_eq = sum(v["ens_seq_identical"] for v in best_ens.values())
    n_up = sum(1 for v in best_up.values() if v["uniprot_acc"])
    n_up_eq = sum(v["uniprot_seq_identical"] for v in best_up.values())
    print(f"Wrote {out_path}")
    print(f"  Ensembl matched: {n_ens}/176 (sequence identical to RefSeq: {n_ens_eq})")
    print(f"  UniProt matched: {n_up}/176 ({len(unique_up_accs)} unique accessions; sequence identical to RefSeq: {n_up_eq})")


if __name__ == "__main__":
    main()
