# Intended pair universe

```bash
python3 non_type_analysis/04_pairs/build_pairs.py --panel /absolute/path/frozen/panel.tsv --out /absolute/path/new_pairs
```
With 2,241 species and exactly one type anchor plus five non-type isolates each, expect 11,205 SS non-type/type pairs and 22,410 SS non-type/non-type pairs. SGDS counts depend on genus membership. The default panel includes only the selected species and their anchors; this is not the entire original 30,495 type genome panel. A separate sensitivity design may include additional verified same-genus type anchors from the original panel. Record that universe independently. Within-genus pairs are sufficient for the originally defined SS versus SGDS analysis; not for global between-genus analyses. Use each group for all four methods, never independently change the candidate universe by method.

Every score must be reconciled to this table, including missing results, and each comparison stratum must remain identifiable. Type/type SGDS within this panel provides a limited baseline; use the existing original type-type results for the broader baseline. Pairwise observations are not independent. Species/genus-level weighting and resampling are required for inference.
