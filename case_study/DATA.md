# Data Inputs

Raw survey files are not redistributed in this repository due to file size (~2.9 GB) and original redistribution terms. All inputs required to reproduce Section 6 and the Supplementary Material tables come directly from the **Egger et al. (2022) public replication archive**.

## Egger et al. (2022) public replication archive

Obtain the public replication package for *General Equilibrium Effects of Cash Transfers: Experimental Evidence from Kenya* (Egger, Haushofer, Miguel, Niehaus, and Walker, *Econometrica*, 2022) from the Econometric Society supplementary materials (or the Harvard Dataverse / AEA replication archive) and place the four `.dta` files under `case_study/data/` using the relative paths below (or point `GCE_CASE_DATA` to an equivalent directory):

| Relative path under `case_study/data/` | SHA-256 | Role |
|---|---|---|
| `egger2022/data/GE_VillageLevel_ECMA.dta` | `b06de3fa48b8eba38a92100c6df053409764ed7bc9f507c8ed546e8f08e366ff` | Village assignment and sublocation design |
| `egger2022/data/GE_HHLevel_ECMA.dta` | `482d4482e7f1f79efdbf51cb47f46e4a6930aad1227ff5590210a524faf0712e` | Household outcomes aggregated to villages |
| `egger2022/data/GE_HH-Census_Analysis_HHLevel.dta` | `a9a29f49a0f8ab1e4614cfaa7f2f41a34394f5d1f32bb0a4e4714394ae2fde0f` | Household eligibility counts |
| `egger2022/rawdata/VillageBuffers_GE_HHs_1km_Increments_PUBLIC.dta` | `585959622bbf55af503bd99adb7464db8084fafb31e6d0003b30890e43ebeef2` | Public 1 km annuli used to construct the 1 km and 2 km interference networks |

## Note on Leung (2025)

No files from the Leung (2025) archive are required to run the replication pipeline. As documented in `REPLICATION_AUDIT.md`, the exact centroid-distance matrix underlying the published tables in Leung (2025) is restricted, while the public supplement contains only a synthetic distance matrix. Published table entries from Leung (2025) are therefore stored and checksum-validated separately in `output/leung_published_benchmark.csv`, and all DIM/IPTW/MRN comparisons in this paper are conducted on the common public networks built solely from the Egger et al. (2022) files above.

No individual-level data are committed to this repository. The versioned files in `output/` contain only aggregate estimates, diagnostics, tables, and Figure 1.
