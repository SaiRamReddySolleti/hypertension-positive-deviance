# Data

The analysis uses public-use files from the **National Health and Nutrition Examination Survey (NHANES)**,
published by the National Center for Health Statistics (NCHS). They are not stored in this repository.

```bash
bash data/download_nhanes.sh
```

downloads all 18 files (about 51 MB) into the folders below. Every URL was checked against the copies
used for the reported results (same file sizes, Dec 2026).

| Folder | Cycle | Files |
|---|---|---|
| `NHANES_2017_2018/xpt/` | 2017–2018 (development) | DEMO_J, BPXO_J, BPQ_J, BMX_J, DR1TOT_J, DR2TOT_J, ALQ_J, PAQ_J, SMQ_J |
| `NHANES_2021_2023/xpt/` | August 2021–August 2023 (validation, replication) | DEMO_L, BPXO_L, BPQ_L, BMX_L, DR1TOT_L, DR2TOT_L, ALQ_L, PAQ_L, SMQ_L |

| File | Content |
|---|---|
| DEMO | Demographics, income (poverty-income ratio), survey weights, strata and PSUs |
| BPXO | Oscillometric blood pressure |
| BPQ | Blood-pressure questionnaire (diagnosis, medication) |
| BMX | Body measures (BMI) |
| DR1TOT, DR2TOT | Total nutrient intakes, 24-hour dietary recall days 1 and 2 |
| ALQ, PAQ, SMQ | Alcohol use, physical activity, smoking |

The auscultatory blood-pressure file (BPX_J) and the 2017–March 2020 pre-pandemic files are not used.

NHANES protocols are approved by the NCHS Research Ethics Review Board and all participants gave written
informed consent. This is a secondary analysis of de-identified public-use data.
