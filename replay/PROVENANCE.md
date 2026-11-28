# Evidence provenance

The source artifact is the research project's `four-percent.zip`, with SHA-256 `a10cb72128b5ae109b5cbb26871c47b22f7de3be8e03b9e1de91d92aa8c4cba3`. During preparation, all 65 source-tree members were compared byte for byte with the original research working files. The two remaining payloads are the standard and sparse output records written by the original packer. Both outputs have been reproduced from the public evidence. The 67 member pairs, their original and public hashes, and both manifest hashes are recorded in [origin.json](origin.json).

| Source group | Origin and role |
|---|---|
| `old-work/race-three-high`, `old-work/race-three-lower` | Historical computations for this project. These supply numerical zero enclosures and counting records. |
| `repo/research-new-*`, `repo/research-ultra-1643` | Research-generated refined intervals, mixed-frequency and pair certificates, variance bounds, projection witnesses and their supporting scripts and logs. |
| `repo/research-next/audit-method` | Research verifier for the four-percent comparison and its fixed sparse projection coefficients. |
| `replay_short.py`, the Japanese usage notes, and the two result files | Original short-replay entry point, documentation and outputs. |

## Changes for portability

Sixty-one payloads match their source hashes exactly. Three Python files had historical default input directories. Each now resolves the included `old-work` directory from its own location. One JSON provenance field, `variance_file` in `final-T10000-L10000-v2.json`, names the historical input by its basename. This descriptor is for attribution, and the replay obtains the applicable variance from the packaged certificates. Two further JSON files have updated SHA-256 references to the changed members. All numerical witness values and both saved results retain their original values. The exact transformation can be replayed against the original archive using [prepare_from_archive.py](prepare_from_archive.py).

Fifty-seven members are individually browsable in `evidence/`. The ten JSON zero tables larger than 1 MiB are in `bulk-data.zip` under their original relative names. Their uncompressed bytes and hashes match the source. The public manifest is pinned in [verify.py](verify.py). [SHA256SUMS](SHA256SUMS) also covers the checker, the bulk archive, the receipts, and the documentation.

The computational package consists of research scripts, numerical records, logs and documentation from the stated source. NumPy and python-flint, including its FLINT/Arb implementation, are installed separately from their respective distributions. The public package contains no interpreter, third-party numerical library or Lean source tree. Scholarly attribution for the prime-race theory belongs with the manuscript. The original short archive supplies no license declaration for its research payloads. Release license terms for those payloads are a decision of the rights holder.
