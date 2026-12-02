# Step 3 — Raw data validation

All ten cycles; no age restriction. Examination status is RIDSTATR == 2. Missing platelet counts use CBC rows, not DEMO rows.

## Rule results

| Cycle | no_duplicates | all_cbc_in_demo | no_cbc_from_nonexamined | no_seqn_overlap | codebook_counts_equal |
|---|---|---|---|---|---|
| 1999-2000 | PASS | PASS | PASS | PASS | PASS |
| 2001-2002 | PASS | PASS | PASS | PASS | PASS |
| 2003-2004 | PASS | PASS | PASS | PASS | PASS |
| 2005-2006 | PASS | PASS | PASS | PASS | PASS |
| 2007-2008 | PASS | PASS | PASS | PASS | PASS |
| 2009-2010 | PASS | PASS | PASS | PASS | PASS |
| 2011-2012 | PASS | PASS | PASS | PASS | PASS |
| 2013-2014 | PASS | PASS | PASS | PASS | PASS |
| 2015-2016 | PASS | PASS | PASS | PASS | NOT VERIFIED |
| 2017-2018 | PASS | PASS | PASS | PASS | PASS |

## Quality-control observations

| Cycle | Platelet min | Max | <50 | >=900 | Non-integer values | AST min/max/missing | ALT min/max/missing | Exam weights (millions) |
|---|---:|---:|---:|---:|---|---|---|---:|
| 1999-2000 | 11.0 | 708.0 | 4 | 0 | None | 7.0/827.0/528 | 4.0/1163.0/528 | 272.157 |
| 2001-2002 | 12.0 | 999.9 | 3 | 2 | 999.9 | 7.0/279.0/554 | 3.0/1925.0/554 | 279.973 |
| 2003-2004 | 35.0 | 999.9 | 2 | 2 | 999.9 | 7.0/1672.0/502 | 5.0/1997.0/501 | 286.223 |
| 2005-2006 | 4.0 | 1000.0 | 1 | 1 | None | 9.0/193.0/631 | 5.0/272.0/631 | 291.617 |
| 2007-2008 | 28.0 | 1000.0 | 4 | 3 | None | 8.0/1034.0/545 | 4.0/890.0/545 | 297.136 |
| 2009-2010 | 11.0 | 1000.0 | 2 | 2 | None | 8.0/733.0/511 | 6.0/343.0/510 | 301.944 |
| 2011-2012 | 13.0 | 681.0 | 6 | 0 | None | 7.0/597.0/580 | 5.0/1363.0/577 | 306.591 |
| 2013-2014 | 18.0 | 723.0 | 3 | 0 | None | 9.0/882.0/428 | 6.0/536.0/428 | 311.204 |
| 2015-2016 | 14.0 | 777.0 | 3 | 0 | None | 8.0/832.0/488 | 6.0/319.0/488 | 316.481 |
| 2017-2018 | 8.0 | 818.0 | 1 | 0 | None | 6.0/272.0/519 | 2.0/420.0/499 | 320.843 |

All extreme values are retained: severe thrombocytopenia and thrombocytosis can be genuine; 999.9 and 1000 may reflect reporting limits but this is not established by maxima alone. No laboratory values were changed. Non-integer values other than 999.9 require investigation, not automatic deletion.

## Reference comparison

NOT VERIFIED: user reference table not supplied. Expected endpoint examination weight sums are approximately 272 and 321 million; inspect actual values above. These are approximate checks, not exact reference matches.

## Codebook sources and retrieval issues

- 1999-2000: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/LAB25.htm — PASS. 
- 2001-2002: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2001/DataFiles/L25_B.htm — PASS. 
- 2003-2004: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2003/DataFiles/L25_C.htm — PASS. 
- 2005-2006: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2005/DataFiles/CBC_D.htm — PASS. 
- 2007-2008: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2007/DataFiles/CBC_E.htm — PASS. 
- 2009-2010: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/CBC_F.htm — PASS. 
- 2011-2012: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/CBC_G.htm — PASS. 
- 2013-2014: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/CBC_H.htm — PASS. 
- 2015-2016: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/CBC_I.htm — NOT VERIFIED. Could not identify platelet frequency table
- 2017-2018: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/CBC_J.htm — PASS. 
