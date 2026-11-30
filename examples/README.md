# SuperMix example files

These are the example files distributed for SuperMix 2.1 by Scientific Software International (SSI). They're
publicly available, with no login, from SSI's SuperMix Support & Examples page:
https://vpg-ssi-support.atlassian.net/servicedesk/customer/portal/3/topic/be8b7113-7eb0-4b88-9385-539512804ef0/article/2949984

The Manual, the Primer and Hedeker's lecture notes ("Additional material") from the same page are in
`docs/supermix/`.

- `manual/` comes from `SuperMix_all_examples_m.zip` (`all_examples_m.zip` on SSI's page). These are the examples in the SuperMix Manual (Hedeker,
  Gibbons, du Toit & Patterson), arranged by chapter topic (Introduction, Continuous, Binary, Ordinal, Nominal,
  Count, Survival).
- `primer/` comes from `SuperMix_all_examples-3.zip` (`all_examples-3.zip` on SSI's page). These are the examples in the SuperMix Primer.

Each folder holds the data as SuperMix spreadsheets (`.ss3`). Most also have Excel (`.xls`) or SPSS (`.sav`)
copies. The model setups are the `.mum` files. Some examples also have the syntax (`.inp`), data (`.dat`) and
results (`.out`, `.est`, `.ba2`, `.bay2`) that SuperMix wrote when the examples were made (2006–2010).

The datasets come from the studies described in the Manual and Primer, for example:

- the NIMH Schizophrenia Collaborative Study (`SCHIZX`)
- Reisby et al.'s imipramine study (`REISBY`)
- the Television School and Family Smoking Prevention and Cessation Project (`TVSFP`, `tvsfpors`, `SMK*`)
- NESARC (`nesarc_*`)
- the National Health Interview Survey (`nih_recoded`)
- the San Diego homeless study (`SDHOUSE`)
- the aspartame and headache trial (`aspart`)
- MEPS (`meps`)
- Vonesh and Carter's dialyzer data (`vonesh`)

The files are unchanged, with three known problems:

- The Manual's `Binary/TVBC.mum`, `TVBCS.mum` and `TVBS.mum` refer to columns of the 9-column `tvsfpors.ss3`
  in `Ordinal/`, not the 8-column file in `Binary/`.
- Five setups have a semicolon in a title, which stops SuperMix's engine. See
  `docs/SuperMix-program-internals.md`, section 6.
- `Count/aspart1.mum` uses a negative binomial dispersion of 0, for which SuperMix 2.1 prints NaN throughout.

`validation/supermix-runs/` holds the syntax and results that SuperMix 2.1's own engines (the 2017 builds)
produce for every setup here. They're the reference results rustmix is tested against.
