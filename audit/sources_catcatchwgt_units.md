# ICES documentation on CatCatchWgt units (for F-B16)

**Question:** do ICES documents explain the whole country-year blocks of DATRAS `CatCatchWgt`
(`SpeciesCategoryWeight`) that sit at about 1/100 of the length-based biomass (`audit/diagnosis_measured_weight.md`)?

**Answer:** yes. ICES has documented a ×100 unit error in pre-2004 North Sea catch weights since 2022, with a list of
country × quarter years to check. As of the 2024 report it was not corrected in DATRAS. A second, separate problem
inflates catch weights ×2–3 where HL records are split by sex. Both affect any use of `CatCatchWgt` as an independent
B_obs.

## Sources

1. **ICES (2022). International Bottom Trawl Survey Working Group (IBTSWG).** *ICES Scientific Reports* 4:65.
   https://doi.org/10.17895/ices.pub.8199 (figshare 20502828). §3.3 "Catch weights"; Annex 8 working document.
2. **ICES (2023). IBTSWG.** *ICES Scientific Reports* 5:80. https://doi.org/10.17895/ices.pub.23743989.
   §3.3 "Catch weight issues in DATRAS"; Annex 7 (A7.1, Reecht et al., IMR, "Catch weight errors in Norwegian
   DATRAS data").
3. **ICES (2025). IBTSWG (outputs from 2024 meeting).** *ICES Scientific Reports* 7:33.
   https://doi.org/10.17895/ices.pub.28562888. §3.3 "Outcome of the intersessional group on CatCatchWgt reporting
   issues in DATRAS".
4. **ICES (2026). IBTSWG (outputs from 2025 meeting).** *ICES Scientific Reports* 8:52.
   https://doi.org/10.17895/ices.pub.33197865. §3.8 (UK-England data review), §3.9 "DATRAS 'duplicated' catch weights
   issue".
5. **ICES Data Centre. DATRAS data products units** (`DATRAS_dataproducts_units.pdf`, also shipped with our 9 Nov 2026
   download): `CatCatchWgt` and `SubWgt` are in grams. It has no country- or year-specific notes.

## What they say

- **The ×100 error (ref. 1, §3.3).** German national data and DATRAS differed "by a factor of 100, with the values
  reported in DATRAS being 100 times smaller". Other NS-IBTS nations showed the same pattern "for years prior to 2004",
  and the exact years vary by country because of later re-uploads. The assumed cause: "Up until [2003], catch weight
  was reported in 100 g units (ICES, 1999). With the exchange format, the reporting unit was altered to grams, and
  therefore a lack of conversion of historical weight records … might serve as an explanation for the deviation
  factor of 100 (ICES, 2003)." The issue was first raised in 2016. Data providers were asked to report conversion
  factors so that the Data Centre could correct the data.
- **Norway confirmed (ref. 2, A7.1).** A comparison with IMR's national database showed "before 2004, catch weights
  were reported at one hundredth of their actual value", except for two surveys (1997 and 2003). From 2004, nine
  Norwegian surveys had weights at **one tenth** of the true value. Others were over-reported ×2–3 because a
  sex-aggregated `CatCatchWgt` was repeated on each sex-split HL record. The same duplication was found in Scottish
  elasmobranch data since 2013.
- **Status (ref. 3).** "As of April 2024, the issues with reported CatCatchWgt in DATRAS were yet to be fully
  addressed." Warnings were added to the download disclaimer, and it was recommended that the original values be kept
  with any corrections in a new field.
- **England (ref. 4, §3.8).** Earlier Cefas uploads to NS-IBTS Q1 were "in 100 g, as per specified in an earlier
  version of the IBTS manual", and Q1 data were also raised to catch per hour (×2). The example rows are 1978–1982.
  §3.9: the duplicated-weights issue also affects some UK and NL records. Option 2 (aggregate sexes in HL) was
  preferred, but nothing had been applied.

## Comparison with our blocks (NS-IBTS Q1, 30-min hauls, 1985–2015)

"Our ×100 block" = country-years where more than 80% of complete-coverage hauls have measured/length-based ratio ≈ 0.01
(`audit/outputs/measured_weight/factor100_by_country_year.csv`).

| Country | ICES 2022 Table 3.1, Q1 years needing checks | Our ×100 block (within 1985–2015) | Agreement |
|---|---|---|---|
| Denmark | 1971–1979, 1982–1999 | 1985–1999 | matches |
| England | 1967–2003 | GB 1985–2003 (only 9 years with complete weights) | matches |
| Germany | 1967–2003 | 1990–2003 | matches from 1990. DE 1985–89 is not flagged in our data (possibly re-uploaded) |
| Norway | 1971–1972, 1974–1996, 1998–2003 | 1989–2002 (13 years) | broadly matches. The ICES gaps (1997) agree with IMR's "one survey in 1997 without inconsistency" |
| Sweden | 1972–2001 | 1985–2001 | matches exactly at the end year |
| France | 1978–1980, 1982–1998 | none | **disagrees**: no ×100 block in our FR data (possibly corrected by re-upload) |
| Netherlands | 1965–2007 | none (only 7 years with complete weights) | can't assess: NL weight coverage is 16% |
| Scotland | 1967–1974 | none (2 years with complete weights) | outside our period |

So the ×100 correction in `diagnosis_measured_weight.md` is the documented fix for DK, England, DE, NO and SE. It
should still be applied by country-year from the data, as we did, not from Table 3.1 alone, because some years were
re-uploaded. Two caveats are not handled by that correction:

1. **Sex-split duplication (×2–3)** in NO and Scottish data, and some UK/NL records. These are summed in our measured
   weight wherever HL rows are split by sex. Most cases date from 2004 on, which is not ×100-flagged, so they would
   inflate measured B_obs there.
2. **NO 2004+ at one tenth** for nine surveys (ref. 2). Our country-year screen looked for ×100 only.

Neither affects the decided B_obs options (B2 in-house, B1 FishGlob). Both are length-based and don't use
`CatCatchWgt`. They matter only if measured weight is used later.
