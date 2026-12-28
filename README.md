# Iodine budgets and missing edges in absorption-matched EUV resists

Computational supplement, version 19. All new results concern simulated latent images.

This distribution keeps the original computational release in Kwon_EUV_v17_GitHub and includes an extension in Bridge. The original title and citation in the first directory identify the historical computations. Its Figure 3 is now Figure S15. Use Bridge/figures for the current Figure 3 and TOC. Use the original ACS numbering for Figures 1, 2, 4 and S1–S14. The original RSC graphics are outside this numbering scheme.

Use a clean copy on Linux, Python 3.12 and GNU Make. Check the manifest before regenerating outputs.

```bash
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r Kwon_EUV_v17_GitHub/requirements.txt
make -C Kwon_EUV_v17_GitHub all
make -C Bridge all
```

The above rebuilds the derived analyses from field summaries. For the original native sample and the new field calculations use GCC/G++ (C++17) and run the following in a disposable copy.

```bash
make -C Kwon_EUV_v17_GitHub verify-lock
WORKERS=3 make -C Bridge replay
```

Read both README files and Bridge/PLAN.md for derivation and scope. Kwon_EUV_v17_GitHub/results contains confirm_summary.csv and map_summary.csv. Its data directory contains the prior raw input sets. New raw results live in Bridge/data. The original library includes literature readings with their own attribution. This bundle does not confer any additional rights in third-party material.
