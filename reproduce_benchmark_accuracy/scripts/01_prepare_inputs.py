#!/usr/bin/env python3
"""Prepare standardized GRCh38 discordant-transcript benchmark inputs and truth.

Reads the GRCh38 discordant-transcript dataset (176 RefSeq transcripts, 20,649
20-aa/step-10 tiles; 20,566 resolvable, 83 unresolvable) and NCBI RefSeq GTF /
protein FASTA from `reproduce_grch37_grch38_results/`, and emits clean per-tool inputs and
a unified truth table (including both primary-chromosome and patch-placement
ground-truth coordinates) into `reproduce_benchmark_accuracy/work/`.
"""

import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
BGW = REPO / "reproduce_grch37_grch38_results"
GRCH38_TRUTH = BGW / "grch38" / "truth"
GRCH38_RES = BGW / "grch38" / "results" / "tiles"
GRCH38_DATA = BGW / "data" / "grch38"
WORK = ROOT / "work"

# RefSeq GRCh38.p14 primary chromosome accession -> canonical Ensembl/UCSC name
NC_TO_CHROM = {
    "NC_000001.11": "1",  "NC_000002.12": "2",  "NC_000003.12": "3",
    "NC_000004.12": "4",  "NC_000005.10": "5",  "NC_000006.12": "6",
    "NC_000007.14": "7",  "NC_000008.11": "8",  "NC_000009.12": "9",
    "NC_000010.11": "10", "NC_000011.10": "11", "NC_000012.12": "12",
    "NC_000013.11": "13", "NC_000014.9":  "14", "NC_000015.10": "15",
    "NC_000016.10": "16", "NC_000017.11": "17", "NC_000018.10": "18",
    "NC_000019.10": "19", "NC_000020.11": "20", "NC_000021.9":  "21",
    "NC_000022.11": "22", "NC_000023.11": "X",  "NC_000024.10": "Y",
    "NC_012920.1":  "MT",
}

_ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def parse_gtf_attrs(attr_str: str) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = defaultdict(list)
    for k, v in _ATTR_RE.findall(attr_str):
        out[k].append(v)
    return out


def positions_to_blocks_str(pos_set: Set[int]) -> str:
    if not pos_set:
        return ""
    s = sorted(pos_set)
    blocks: List[List[int]] = []
    for g in s:
        if blocks and g == blocks[-1][1] + 1:
            blocks[-1][1] = g
        else:
            blocks.append([g, g])
    return ",".join(f"{a}-{b}" for a, b in blocks)


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)

    # 1. Load transcript types from reproduce_grch37_grch38_results transcript_results.tsv.gz
    tx_type: Dict[str, str] = {}
    with gzip.open(GRCH38_RES / "transcript_results.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tx_type[r["transcript_id"]] = r["type"]

    # 2. Load full transcript metadata from truth/transcripts.tsv.gz
    tx_meta: Dict[str, Dict[str, str]] = {}
    prot_to_tx: Dict[str, str] = {}
    with gzip.open(GRCH38_TRUTH / "transcripts.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tid = r["transcript_id"]
            if tid in tx_type:
                r["type"] = tx_type[tid]
                r["chrom"] = NC_TO_CHROM.get(r["contig"], r["contig"])
                tx_meta[tid] = r
                prot_to_tx[r["protein_id"]] = tid

    assert len(tx_meta) == 176, f"Expected 176 discordant transcripts, got {len(tx_meta)}"

    # 3. Extract subset GTF (transcript/exon/CDS/start_codon/stop_codon) and gene symbols/GeneIDs
    gtf_path = GRCH38_DATA / "GCF_000001405.40_GRCh38.p14_genomic.gtf"
    gene_ids_needed: Set[Tuple[str, str]] = set()
    tx_gtf_lines: List[str] = []
    gene_info: Dict[str, Tuple[str, str]] = {}  # tid -> (gene_symbol, ncbi_gene_id)

    tid_re = re.compile(r'transcript_id "([^"]+)"')
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            m = tid_re.search(line)
            if not m:
                continue
            tid = m.group(1)
            if tid not in tx_meta:
                continue
            cols = line.rstrip("\n").split("\t")
            contig = cols[0]
            if contig != tx_meta[tid]["contig"]:
                continue
            tx_gtf_lines.append(line)
            attrs = parse_gtf_attrs(cols[8])
            gid = attrs.get("gene_id", [""])[0]
            if gid:
                gene_ids_needed.add((contig, gid))
            if tid not in gene_info:
                sym = attrs.get("gene", [gid])[0]
                ncbi_gid = ""
                for x in attrs.get("db_xref", []):
                    if x.startswith("GeneID:"):
                        ncbi_gid = x.split(":", 1)[1]
                        break
                gene_info[tid] = (sym, ncbi_gid)

    # Also collect the parent gene rows from the GTF
    gid_re = re.compile(r'gene_id "([^"]+)"')
    gene_gtf_lines: List[str] = []
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 4)
            if len(cols) < 4 or cols[2] != "gene":
                continue
            m = gid_re.search(line)
            if m and (cols[0], m.group(1)) in gene_ids_needed:
                gene_gtf_lines.append(line)

    out_gtf = WORK / "discordant_refseq.gtf"
    with open(out_gtf, "w") as out:
        for line in gene_gtf_lines:
            out.write(line)
        for line in tx_gtf_lines:
            out.write(line)
    print(f"Wrote {out_gtf} ({len(gene_gtf_lines)} gene rows, {len(tx_gtf_lines)} tx/exon/CDS rows)")

    # 4. Extract RefSeq protein sequences for the 176 discordant proteins
    prot_seqs: Dict[str, str] = {}
    prot_faa = GRCH38_DATA / "GCF_000001405.40_GRCh38.p14_protein.faa.gz"
    cur_pid = None
    cur_buf: List[str] = []
    with gzip.open(prot_faa, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur_pid is not None:
                    prot_seqs[cur_pid] = "".join(cur_buf)
                pid = line[1:].split()[0]
                cur_pid = pid if pid in prot_to_tx else None
                cur_buf = []
            elif cur_pid is not None:
                cur_buf.append(line.strip())
    if cur_pid is not None:
        prot_seqs[cur_pid] = "".join(cur_buf)

    out_faa = WORK / "discordant_proteins.faa"
    with open(out_faa, "w") as out:
        for tid in sorted(tx_meta):
            pid = tx_meta[tid]["protein_id"]
            seq = prot_seqs[pid]
            out.write(f">{pid} transcript={tid} type={tx_meta[tid]['type']} gene={gene_info[tid][0]}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i : i + 80] + "\n")
    print(f"Wrote {out_faa} ({len(prot_seqs)} / 176 proteins)")

    # 5. Load placement_residues.tsv.gz to reconstruct exact patch truth blocks per tile
    # Structure: placement_res[(tid, placement_contig)][residue_1based] = (g1, g2, g3) (ints or None)
    placement_res: Dict[Tuple[str, str], Dict[int, Tuple[Optional[int], Optional[int], Optional[int]]]] = defaultdict(dict)
    placement_strand: Dict[Tuple[str, str], str] = {}
    with gzip.open(GRCH38_TRUTH / "placement_residues.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tid = r["transcript_id"]
            if tid not in tx_meta:
                continue
            key = (tid, r["placement_contig"])
            placement_strand[key] = r["placement_strand"]
            res = int(r["residue"])
            cod = tuple(int(r[c]) if r[c] != "NA" else None for c in ("g1", "g2", "g3"))
            placement_res[key][res] = cod

    tx_to_placements: Dict[str, List[str]] = defaultdict(list)
    for tid, pcontig in sorted(placement_res):
        tx_to_placements[tid].append(pcontig)

    # 6. Load tile_results.tsv.gz (which already has the 20,649 tiles + fastCDS 4 modes)
    tiles_rows = []
    tx_tile_counts: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0])  # [total, resolvable, unresolvable]
    with gzip.open(GRCH38_RES / "tile_results.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tid = r["transcript_id"]
            meta = tx_meta[tid]
            aa_s, aa_e = int(r["aa_start"]), int(r["aa_end"])
            n_aa = aa_e - aa_s + 1
            resolvable = 1 if (r["truth_state"] == "complete" or r["rescued_by_placement_only"] == "1") else 0
            tx_tile_counts[tid][0] += 1
            tx_tile_counts[tid][1 if resolvable else 2] += 1

            # Build exact complete placement blocks for this tile (if any)
            pblocks: Dict[str, str] = {}
            for pcontig in tx_to_placements.get(tid, []):
                rmap = placement_res[(tid, pcontig)]
                pos: Set[int] = set()
                ok = True
                for aa in range(aa_s, aa_e + 1):
                    cod = rmap.get(aa)
                    if cod is None or any(x is None for x in cod):
                        ok = False
                        break
                    pos.update(cod)  # type: ignore[arg-type]
                if ok and len(pos) == 3 * n_aa:
                    pblocks[pcontig] = positions_to_blocks_str(pos)

            tiles_rows.append({
                "query_id": r["query_id"],
                "transcript_id": tid,
                "protein_id": meta["protein_id"],
                "gene_symbol": gene_info[tid][0],
                "type": r["type"],
                "contig": meta["contig"],
                "chrom": meta["chrom"],
                "strand": meta["strand"],
                "aa_start": aa_s,
                "aa_end": aa_e,
                "category": r["category"],
                "truth_state": r["truth_state"],
                "truth_blocks": r["truth_blocks"],
                "resolvable": resolvable,
                "rescued_by_placement_only": int(r["rescued_by_placement_only"]),
                "placement_truth_json": json.dumps(pblocks, separators=(",", ":")),
                "fastcds_map_class": r["map_class"],
                "fastcds_map_blocks": r["map_blocks"],
                "fastcds_internal_class": r["internal_class"],
                "fastcds_internal_blocks": r["internal_blocks"],
                "fastcds_bam_class": r["bam_class"],
                "fastcds_bam_blocks": r["bam_blocks"],
                "fastcds_bamplacements_class": r["bamplacements_class"],
                "fastcds_bamplacements_blocks": r["bamplacements_blocks"],
                "fastcds_any_placement_correct": int(r["any_placement_correct"]),
            })

    # Write unified discordant_tiles.tsv.gz
    out_tiles = WORK / "discordant_tiles.tsv.gz"
    fieldnames = list(tiles_rows[0].keys())
    with gzip.open(out_tiles, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(tiles_rows)
    print(f"Wrote {out_tiles} ({len(tiles_rows)} tiles; {sum(x['resolvable'] for x in tiles_rows)} resolvable)")

    # Write discordant_transcripts.tsv
    out_tx = WORK / "discordant_transcripts.tsv"
    tx_fields = [
        "transcript_id", "protein_id", "gene_symbol", "ncbi_gene_id", "type",
        "contig", "chrom", "strand", "protein_len", "gtf_flags", "classes",
        "aln_ops", "n_tiles", "n_resolvable", "n_unresolvable",
    ]
    with open(out_tx, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tx_fields, delimiter="\t")
        w.writeheader()
        for tid in sorted(tx_meta):
            m = tx_meta[tid]
            sym, ngid = gene_info[tid]
            nt, nr, nu = tx_tile_counts[tid]
            w.writerow({
                "transcript_id": tid,
                "protein_id": m["protein_id"],
                "gene_symbol": sym,
                "ncbi_gene_id": ngid,
                "type": m["type"],
                "contig": m["contig"],
                "chrom": m["chrom"],
                "strand": m["strand"],
                "protein_len": m["protein_len"],
                "gtf_flags": m["gtf_flags"],
                "classes": m["classes"],
                "aln_ops": m["aln_ops"],
                "n_tiles": nt,
                "n_resolvable": nr,
                "n_unresolvable": nu,
            })
    print(f"Wrote {out_tx} ({len(tx_meta)} transcripts)")

    # Write tool-ready query files:
    # - discordant_tiles_tx.tsv (for GenomicFeatures: transcript_id, aa_start, aa_end, query_id)
    # - discordant_tiles_prot.bed (for protein-keyed tools: protein_id, aa_start, aa_end, query_id)
    with open(WORK / "discordant_tiles_tx.tsv", "w") as f_tx, \
         open(WORK / "discordant_tiles_prot.bed", "w") as f_pr:
        for row in tiles_rows:
            f_tx.write(f"{row['transcript_id']}\t{row['aa_start']}\t{row['aa_end']}\t{row['query_id']}\n")
            f_pr.write(f"{row['protein_id']}\t{row['aa_start']}\t{row['aa_end']}\t{row['query_id']}\n")
    print("Wrote discordant_tiles_tx.tsv and discordant_tiles_prot.bed")


if __name__ == "__main__":
    main()
