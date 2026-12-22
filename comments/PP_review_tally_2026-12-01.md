# Patrice's review of the manuscript: what was integrated, and the comment tally

Source: `comments/ms_BACE_PP.docx` (Patrice's tracked changes and comments, made 20–25 November 2026
on the 11 November render of `ms/ms.qmd`). Integrated into `ms/ms.qmd` and `bib/BACE.bib` on
1 December 2026. The manuscript text had not changed between that render and the integration, apart
from the AI declaration and two Discussion paragraphs Dan edited on 11 November, so every edit mapped
cleanly onto the current source.

## In numbers

| | Count |
|---|---|
| Paragraphs with tracked changes | 31 (30 in the text, 1 in the auto-generated reference list) |
| Tracked changes integrated | all 30 text paragraphs, with the eight departures listed below |
| Comments | 31 |
| Comments resolved in the text | 20 |
| Comments needing an author decision or new writing | 7 |
| Comments noted, no action needed | 4 |

## Where the integrated text departs from Patrice's tracked wording

These are the places where his wording was not taken literally. Each is easy to revert.

1. **"packages incorporating phylogenetic information *generally* return a single completed dataset"** (Introduction). Patrice struck "generally". Kept it: *phylomice* does produce multiple imputations (Table 1), so the sentence is false without it.
2. **"a separate species-level random effect can account for similarities not explained by the phylogeny, *or other sources of non-independence*"** (How it works). The addition was not taken. BACE supports only the phylogenetic and the species random effects (Table 1, note a), so the sentence would promise something the package cannot do.
3. **Branch-length transformations** (How it works). Patrice simplified the sentence and dropped "on an ultrametric tree" and "with the transform parameter estimated externally". The simpler structure was kept, but both facts were put back in his wording ("…on an ultrametric tree) can be fitted by transforming the tree before imputation, with the transformation parameter estimated using established methods"), because BACE does not estimate these parameters itself and the OU transform needs an ultrametric tree.
4. **Samples of trees** (How it works). "Each imputation is then fitted on each tree independently" would mean every imputation uses every tree. It now reads "Each imputation run is then fitted on its own tree from this sample", which is what happens.
5. **"biologically-informed estimates"** (Discussion, last paragraph). The hyphen was not added: "-ly" adverb compounds are not hyphenated, and the phrase appears unhyphenated two paragraphs earlier.
6. **zRMSE → RMSE** (Figure 3 caption and Discussion). Patrice twice struck the "z". Not applied, because the Methods define zRMSE with an equation and the Results use it; dropping the "z" in two places would leave the paper inconsistent. Decision for Dan when the simulation section is rewritten for the 2026-11 campaign (the figure's axis already says "Standardised RMSE", so "standardised RMSE" throughout would be the simplest resolution).
7. **Small slips in the tracked text were corrected rather than copied**: "exiss" → "exist", "we can tested" → "we can test", "social group" → "social grouping" (as used everywhere else), "carried in two phases" → "carried out in two phases", "e.g," → "e.g.,", "ofnon-missing" → "of the observed", "trims a portion of" → "removes a portion of", "behviour" → "behaviour", the doubled "of the of the", and "Markov chain Monte Carlo (MCMC) parameter" → "MCMC convergence of each parameter in each trait model".
8. **M → *m***. Patrice changed one "M = 20" to "*m*". The simulation section used both; it now uses *m* throughout, including in the coverage formula and the Figure 4 caption, to match the Introduction.

Everything else was taken as written, including the affiliation ("Faculty of Science and Technology"), the new section heading ("How does it work?"), the deletion of "and informing vulnerability assessments and conservation policy" from the abstract, the rewritten Figure 2 caption, and the "treated as missing" wording for the bird cross-validation.

## The 31 comments

Status: **Done** = resolved in the text; **Decision** = needs an author decision or new writing; **Noted** = no action needed.

| # | Where | Patrice's comment (shortened) | Status | What was done, or what is needed |
|---|---|---|---|---|
| 1 | Abstract, point 4 | "informing vulnerability assessments and conservation policy" is a stretch | Done | Deleted, as in his tracked change. |
| 2 | Intro ¶1 | "(PCMs)" only used once | Done | Abbreviation removed. |
| 3 | Intro ¶1 | The "phylogenetic information supports vulnerability assessments" sentence belongs later; jump straight to trait databases being plagued by missing data, then argue that imputation has already enabled good things | Done | Sentence moved to the end of Intro ¶2, after "both phylogenetic prediction … and multiple imputation … have been used", reworded as "Such imputations have already supported …". Revert if the old order is preferred. |
| 4 | Intro ¶1, "Global North" | Add Pyšek et al. 2008, Etard et al. 2020, White et al. 2021 | Done | All three added to the bib (details checked against Crossref) and cited. |
| 5 | Intro ¶2, "model parameters" | Cite Jackson et al. 2017 (borrowing of strength in multivariate meta-analysis) | Decision | Not added. The paper is about study weights in multivariate meta-analysis; its link to data augmentation is not obvious. If wanted: Jackson, White, Price, Copas & Riley (2017) *Stat. Methods Med. Res.* 26:2853–2868, doi 10.1177/0962280215611702. |
| 6 | Intro ¶2, "chained equations" | Citation for mice and others? | Done | van Buuren & Groothuis-Oudshoorn 2011 and van Buuren 2018 cited there. |
| 7 | How it works ¶2 | Add the Pottier et al. 2024 TREE paper for the species-level effect | Done | Cited (already in the bib). |
| 8 | How it works ¶2 | The final-phase description is hard to follow | Done | Last two sentences rewritten: the other traits' missing values are filled with their latest draws, the trait's own stay missing, each run keeps its final models and one completed dataset. |
| 9 | Figure 1 | "Repeat sweeps" is unclear and not in the text; dislikes "sweep" | Decision | The figure is a PNG (`vignettes/figs/bace_workflow_final_phase.png`) with no editable source in the repo. The label should become "Repeat passes" to match the text. Dan has the drawing source? |
| 10 | Code example | Annotate each argument | Done | One plain comment per argument. |
| 11 | Figure 2 | Caption and figure text sound AI-written; rephrase manually | Done | Caption: Patrice's edits applied. Figure text: all 54 labels in `vignettes/figs/bace_function_map.svg` reworded in plain language on 23 December (every function and argument named was checked against BACE 1.0.6) and the PNG regenerated; the manuscript needs a re-render to pick it up. |
| 12 | Simulation design | n = 100 is high; test ~25 species for small comparative analyses? | Decision (Dan, Shinichi) | The 2026-11 campaign covers n = 100 and 500. An n = 25 or 50 add-on is cheap to run (minutes per dataset), but expect many singular fits at n = 25 with 30% missingness. |
| 13 | Simulation design | Why did traits with a single observed category occur in simulated data? | Noted | The old generator cut ordinal and categorical traits at fixed cutpoints, which could leave a level empty when phylogenetic signal was high. BACE 1.0.4 cuts at population thresholds and records level counts, so this largely disappears in the 2026-11 campaign; the paragraph will be rewritten with it. |
| 14 | Simulation design | "the resulting dataset": which one? | Done | Now "the dataset completed by these initial passes". |
| 15 | Coverage paragraph | Too much passive voice | Done | Rewritten in the active voice. |
| 16 | Reference-values paragraph | Confusing | Done | Rewritten: what the references are, what extra information they use, why they are optimistic. |
| 17 | Figure 3 | "Really good performance!" | Noted | — |
| 18 | Figure 3 | One legend is duplicated | Done | The dashed reference lines added a second λ legend; they are now excluded from the legend (`show.legend = FALSE`). Verified by rebuilding the figure. |
| 19 | Figure 3 caption | Say what continuous 1 and 2 are, and the numbers for ordinal and categorical | Done | Sentence added to the caption. |
| 20 | Results | Why is bias larger when phylogenetic signal is higher? | Decision | Needs a sentence. The same pattern is in the 2026-11 campaign (slope attenuation grows from −0.02 to −0.04 with signal at n = 100, and is −0.01 at n = 500), so it is a small-sample effect that shrinks with n. Already on the open list for the Results rewrite. |
| 21 | Bird case study | Give the four categories in brackets | Done | "(solitary; singly or in pairs; pairs or family groups; flocks or colonies)". |
| 22 | Bird case study | "631 species from 38 entire families": not sure what you mean | Done | Now "all 631 species of 38 families, the latter testing predictions for clades without any records". |
| 23 | Bird case study | Writing odd; dislikes "hid/hidden" for cross-validation | Done | Rewritten with "treated as missing" and "cross-validated", in the text and the Figure 5 caption. |
| 24 | Figure 5 | The frog looks AI-generated; replace, or use silhouettes | Decision (Dan) | Inset is `vignettes/figs/treefrog_scientific.png` in panel (b). A PhyloPic silhouette is the easy replacement (check the licence). |
| 25 | Figure 5 caption | The social-category imputation doesn't seem to work well | Noted | The Discussion already says rare categories were recovered poorly. No change. |
| 26 | Discussion ¶2 | Add detail and cite the figures | Decision | This paragraph is a stub (ends mid-sentence). To be written from the 2026-11 campaign results. |
| 27 | Discussion ¶2 | "~300 species" is still pretty large | Decision | Same decision as comment 12. |
| 28 | Discussion ¶3 | Also cite doi 10.1073/pnas.1803456116 | Done | That is Fournier et al. 2019, *PNAS*, "Predicting future invaders and future invasions"; added as "predicted future invasive species". Check that is the intended use. |
| 29 | Discussion, last ¶ | Shorten or split the last sentence | Noted | The paragraph Patrice read was already rewritten on 11 November; its last sentence is now shorter. Dan to judge. |
| 30 | Author contributions | PP: add conceptualization and validation | Done | Added (Dan, 1 December): PP now has conceptualization, data curation, investigation (amphibian case study), validation, writing — review and editing. |
| 31 | Data availability | Needs an AI statement | Done | Added 30 November. |

Patrice also edited punctuation in one reference-list entry; the list is generated from the bib file, so nothing to do there.

## Still to do (from this review)

- Decisions 5, 9, 12/27, 20, 24, 26 above.
- Re-render the manuscript once the simulation section is updated; the four new bib entries and the Figure 3 legend fix are in the source but not yet in `ms/ms.docx`.
