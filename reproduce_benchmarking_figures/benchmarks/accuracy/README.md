# accuracy/

Table S1 with the same tools, versions and data as the original run.

```bash
bash setup.sh ~/fastcds_accuracy                     # conda envs + data
bash run_accuracy.sh ~/fastcds_accuracy              # 5,000 sampled queries
bash run_accuracy.sh ~/fastcds_accuracy QUERY_DIR    # or own queries: strat_v{86,95,116}.bed + _meta.tsv
```

- Versions: [`versions.tsv`](versions.tsv). Input checksums: [`checksums.md5`](checksums.md5).
- Releases: ensembldb and GenomicFeatures on Ensembl 86, TransVar on 95, REST and UniProt on 116 (UniProt 2026_04).
- UniProt FTP `current_release` changes every 8 weeks; after 2026_04, use copies of the two UniProt files.
