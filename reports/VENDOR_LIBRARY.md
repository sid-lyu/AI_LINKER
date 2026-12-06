# Vendor building-block pilot（供应商 building-block 试点库）

Source: Enamine-source compounds retrieved from PubChem (vendor catalog proxy;
stock status not independently verified). Linkers are single hydroxypiperidine/piperazine
amino alcohols; MSA-2 amide + SN38 carbonate.

Vendor linkers after reactive-group filter: 125; conjugates: **127**; after developability gates: **6**.

| rank | ID | vendor CID | linker | MW | cLogP | RotBonds | SAscore | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | VEND-00020 | 145887405 | CCN1CCC(NC(=O)CN2CCCC(O)(C(N)=O)C2)CC1 | 1007 | 5.13 | 15 | 4.98 | 7.9 | 17.3 | 23.6 | 0.8 | **12.4** |
| 2 | VEND-00017 | 154757326 | CCN(CC)CC(=O)N1CCCC(O)(C(N)=O)C1 | 952 | 5.40 | 15 | 4.91 | 8.7 | 36.2 | 17.3 | 2.4 | **16.1** |
| 3 | VEND-00002 | 167885675 | CCN(CC)CCN1CCCC(O)(C(N)=O)C1 | 938 | 5.87 | 16 | 4.87 | 7.1 | 40.9 | 20.5 | 5.5 | **18.5** |
| 4 | VEND-00101 | 4712468 | NCCCN1CCC(O)CC1 | 853 | 6.02 | 14 | 4.20 | 29.9 | 5.5 | 39.4 | 6.3 | **20.3** |
| 5 | VEND-00106 | 2756425 | NCCN1CCC(O)CC1 | 839 | 5.63 | 13 | 4.18 | 31.5 | 6.3 | 44.9 | 1.6 | **21.1** |
| 6 | VEND-00052 | 128964526 | NC(=O)C1(O)CCCN(CCC2CCCC2)C1 | 935 | 7.11 | 14 | 4.85 | 64.6 | 70.1 | 96.1 | 37.8 | **67.1** |

## Caveats

- This is a **pilot**: PubChem's Enamine source is a proxy; the official Enamine SDF
  (≈223k rush-delivery building blocks) requires free registration and could not be downloaded here.
- Only 125 clean amino-alcohol linkers survived reactive-group filtering; a full vendor
  integration needs the official catalog.
- No experimental data; ranking is model-based only.

