# Draft issue for FishGlob_data (not posted)

**Repository:** https://github.com/fishglob/FishGlob_data
**Status:** draft for the user to review and post. Nothing has been sent.

---

**Title:** DATRAS: length–weight join on `taxa + family + genus + rank` silently returns NA weights for taxa whose family/genus differs from the LW table (NS-IBTS)

**Body:**

In `cleaning_codes/get_datras.R`, the length–weight table is joined to the survey data on four columns:

```r
datalw <- read.csv('length_weight/length.weight_DATRAS_3August2023.csv') %>% dplyr::select(-X)
survey.num <- left_join(survey, datalw, by = c("taxa", "family", "genus", "rank"))   # l. 777
survey.wgt <- left_join(survey, datalw, by = c("taxa", "family", "genus", "rank"))   # l. 789
survey2    <- left_join(survey, datalw, by = c("taxa", "family", "genus", "rank"))   # l. 809
```

When the taxon name is in the LW table but its `family` (or `genus`) in the survey data differs from the table, the
join finds no row: `a` and `b` are NA, and so are the length-based weights (`wgtlencpue`, and `wgt` in the
published file). No warning is raised. In NS-IBTS this happens because the WoRMS classification used for the survey
data has moved some genera to new families since the LW table was built.

Line numbers refer to the current `master`. The NS-IBTS file we used (`outputs/Cleaned_data/NS-IBTS_clean.RData`)
is the blob committed in `acde3dc` (tags v2.0.2 and v2.1).

**Affected taxa in NS-IBTS (Q1 1985–2015, our extract):**

| Taxon (`taxa`) | Family in survey data | Family in LW table | Genus in LW table | Haul × taxon records with NA `wgt` |
|---|---|---|---|---|
| *Lumpenus lampretaeformis* | Lumpenidae | Stichaeidae | *Lumpenus* | 630 |
| *Gaidropsarus vulgaris* | Gaidropsaridae | Lotidae | *Gaidropsarus* | 98 |
| *Raniceps raninus* | Ranicipitidae | Gadidae | *Raniceps* | 17 |
| *Leptoclinus maculatus* | Lumpenidae | Stichaeidae | *Leptoclinus* | 7 |
| *Gaidropsarus mediterraneus* | Gaidropsaridae | Lotidae | *Gaidropsarus* | 5 |

The NA weight occurs in 100% of hauls where each of these taxa is present.

A related name mismatch: the survey data carry *Phrynorhombus norvegicus* (Scophthalmidae, genus *Phrynorhombus*).
The LW table has no row with that `taxa`. It has two rows named *Zeugopterus norvegicus*, one with genus
*Phrynorhombus* and one with genus *Zeugopterus*. The join therefore fails on `taxa` for all 136 haul records of
this species.

**Effect.** Any haul-level biomass summed with `na.rm = TRUE` treats these taxa as 0 g. Of the 10,128 NS-IBTS Q1 hauls we
analyse, 1,149 have at least one NA taxon weight. Most of these come from the taxa above; the rest are weight
records with no length data. The loss is small in most hauls (76% lose ≤ 0.1% of biomass), but reaches 25% in one
haul. Because the taxa are regional, the loss is not spatially random.

**Suggested fix (either):**

1. Join on `taxa` (or on `AphiaID` / `worms_id`) only, after checking that the LW table has one row per taxon.
2. Refresh `family` / `genus` in the LW table from the same WoRMS classification used for the survey data.

Also: deduplicate *Zeugopterus norvegicus*, and add *Phrynorhombus norvegicus* as a synonym (or align the name with
the survey data).

A simple guard would catch future cases: after the join, warn if `a`/`b` are NA for any taxon that is in `datalw$taxa`.

**How we found it.** We recomputed FishGlob's length-based weights from DATRAS HL with the LW table. Our values
matched the published `wgt` to within 1% for 99.4% of haul × taxon pairs; the NA records traced to the join above.
We're happy to share the comparison table.
