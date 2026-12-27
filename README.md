# LD phase audit 1.3.0
H. Hamam • MIT license • [Release archive and results](https://github.com/hamamh66/ld-phase-audit/releases/tag/v1.3.0)

This audit compares PopLDdecay2 v0.76 and v0.81 with independently counted haplotypes and major-allele-first genotypes. It tests the consequences of pair selection for the chromosome 22 rankings in the 1000 Genomes example. The restored v0.76 executable comes from release commit 2ad8124f8fa2477b58fb1f7be84377ac64c3e6e7. The v0.81 executable and common data use the revision below. See benchmark.sh for executable SHA-256 digests.

## Offline verification
Use the attached validation ZIP from the release assets or Zenodo. The automatically generated GitHub source ZIP contains code and synthetic inputs. The validation ZIP also includes the aggregate tables and executable evidence. In a fresh extraction run Python 3.10 or later without optimization.

    python3 verify.py
    python3 check_evidence.py v076
    python3 check_evidence.py v081
    python3 compare_versions.py evidence/v076 evidence/v081
    python3 audit.py
    python3 weights.py
    python3 groups.py

These commands check the synthetic panels, bin totals and phase controls, then regenerate the pair partitions, symmetric decomposition and three comparisons in Supplementary File S1. The last command writes groups.csv. For each comparison, block -1 is the full result. The other 58 rows omit one left-endpoint region each at 1, 2 or 5 Mb. These are overlapping sensitivity checks.

## Full replay
Run bash benchmark.sh from a clean checkout on x86-64 Ubuntu 24.04 with libhts3t64, Python, GCC, gzip, curl, shasum, file and standard utilities. Allow 10 GB free. The script checks the upstream binary and data digests, generates filtered panels and executes both calculations. The workflow uploads the evidence directory. The public inputs and software are retrieved from hewm2008/PopLDdecay2 revision ceb3c30233d871799f1f77adb3a3141881b75286. The upstream binary and individual genotypes are excluded from this release.

The separate and shared panels each include five groups. The bilateral, EUR and SAS panels compare AMR with EAS, EUR and SAS separately at jointly eligible sites. The pairs/EUR and pairs/SAS folders contain the two additional independent intersections. Distances are open on the left and closed on the right. Independent 1 kb sums are compared to pooled per-base program totals for 16 group-panel combinations, two formats and 300 bins. Allow 0.00005 per occupied distance plus 0.00005 for reference serialization in each sum. The independent C implementation is sized for these pinned inputs only.

Phase controls use panel A and change one separator or the first call. The 50 kb pair containing the missing call is excluded in that case. The synthetic VCF files have arbitrary identifiers. The versions are compared on identical inputs. File hashes cover decompressed program statistics. The release identifies the restored build and makes no claim about byte identity with any earlier private archive.

