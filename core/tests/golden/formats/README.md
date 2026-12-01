Generated test files for `rustmix-core`'s readers of other programs' data files (five made-up rows).
They were made with these scripts (the SPSS and Excel files with haven's `write_sav` and pandas' `to_excel`):

```r
library(haven)
dd <- data.frame(id = c(1, 1, 2, 2, 3), score = c(2.5, NA, -1.25, 1e6, 0), grp = c("a", "b", "a", "", "c"),
                 cnt = c(1L, 2L, NA, 4L, 5L), scorecode = c(1, 9, 2, 9, 3), stringsAsFactors = FALSE)
for (v in c(8, 10, 12, 13, 14, 15)) write_dta(dd, sprintf("t_v%d.dta", v), version = v)
```

```python
import pandas as pd, numpy as np
d = pd.DataFrame({'id': [1, 1, 2, 2, 3], 'score': [2.5, np.nan, -1.25, 1e6, 0], 'grp': ['a', 'b', 'a', '', 'c'], 'n': [1, 2, None, 4, 5]})
for v in [114, 117, 118, 119]:
    d.to_stata(f't_pd{v}.dta', write_index=False, version=v)
```
