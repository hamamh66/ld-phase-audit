# Allele ordering and marker selection in linkage disequilibrium comparisons

H. Hamam • MIT license • [Zenodo](https://doi.org/10.5281/zenodo.25609273)

Run `python3 verify.py` for exact checks on the four synthetic VCFs.
On x86-64 Linux run `bash benchmark.sh` in a fresh checkout for the complete comparison.
Requires Python 3.10+, GCC, curl, gzip, shasum, sha256sum and standard Linux utilities.
Allow 6 GB of free disk space. This downloads the original PopLDdecay2 Linux executable and public chromosome 22 inputs from the authors' repository, checks their SHA-256 digests, and runs both implementations. No upstream binary or individual human genotypes are redistributed here.

The independent C implementation is sized only for the checked inputs. Use replay.sh with the absolute paths of the public genotype and group files for a standalone calculation. The optional summarise.py requires Matplotlib.

Each synthetic distance contains one isolated SNP pair. Compare the LD outputs to true_r2 and ordered_r2 in expected.csv. For chromosome 22, compare per-base sums pooled into 1 kb intervals with independent sums. The three panels use population-specific filters, the AMR/EAS intersection and the five-group intersection. Group labels and major alleles remain population specific. The evidence directory records paired counts, sums and differences. Deletion analyses use left-endpoint blocks. Results apply to these fixtures and software snapshots.
