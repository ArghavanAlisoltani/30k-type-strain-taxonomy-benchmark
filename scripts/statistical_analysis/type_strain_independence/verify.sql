-- Independent SQLite verification from frozen originals. Import column names follow their source files.
-- SQL reconstructs pairs, tests culture-token intersections and joins the raw scores.
CREATE UNIQUE INDEX manifest_id ON manifest(accession);
CREATE UNIQUE INDEX tax_id ON taxonomy(accession);
CREATE UNIQUE INDEX meta_id ON metadata(gca_accession);
CREATE UNIQUE INDEX core_id ON core(pair_id);

CREATE TABLE taxa AS
SELECT t.*, m.organism_name, m.strain, m.biosample_accession bio, m.gcf_accession gcf, m.type_material_label type_label,
       trim(rx_replace('\s+', ' ', upper_unicode(m.strain))) strain_label
FROM taxonomy t JOIN metadata m ON t.accession=m.gca_accession;
CREATE UNIQUE INDEX accession_id ON taxa(accession);
CREATE INDEX species_id ON taxa(species);
CREATE TABLE species_pairs AS
SELECT x.accession a, y.accession b, x.accession||'||'||y.accession k, x.species, x.genus,
       trim(rx_replace('\s+', ' ', x.bio))<>'' AND x.bio=y.bio same_bio,
       x.strain_label<>'' AND x.strain_label=y.strain_label same_label,
       x.type_label<>'TYPE_MATERIAL' OR y.type_label<>'TYPE_MATERIAL' other_type
FROM taxa x JOIN taxa y ON y.species=x.species AND x.accession<y.accession;
CREATE UNIQUE INDEX positive_key ON species_pairs(k);

-- Preserve the old token grammar for an exact audit of the screen, including its removal of embedded '-' and '.'.
CREATE TABLE tokens AS
WITH fields(accession, source, raw) AS (
    SELECT accession,'strain',strain FROM taxa UNION ALL SELECT accession,'name',organism_name FROM taxa
), grammar(p) AS (VALUES ('(?i)\b(ATCC|DSMZ|DSM|JCM|KCTC|LMG|NCTC|CIP|NBRC|CCUG|VKM|CECT|CGMCC|KACC|CCM|CCTCC|NCCB|BCRC|IFO|CICC|CBS|NIES|IAM|NCIMB|MTCC|NRRL)\s*[-:]?\s*([A-Z]?\d[A-Z0-9.-]*)\b'))
SELECT DISTINCT accession, source,
    upper_unicode(json_extract(j.value,'$[0]'))||':'||
    upper_unicode(replace(replace(json_extract(j.value,'$[1]'),'-',''),'.','')) token
FROM fields, grammar, json_each(rx_all(grammar.p, raw)) j;
CREATE INDEX tokens_acc ON tokens(accession, token, source);
CREATE TABLE legacy AS
WITH evidence AS (
    SELECT p.*, p.same_bio OR p.same_label direct,
       EXISTS (SELECT 1 FROM tokens x JOIN tokens y USING(token)
               WHERE x.accession=p.a AND y.accession=p.b AND x.source='strain' AND y.source='strain') strain_token,
       EXISTS (SELECT 1 FROM tokens x JOIN tokens y USING(token)
               WHERE x.accession=p.a AND y.accession=p.b) any_token
    FROM species_pairs p
)
SELECT evidence.*, (NOT direct AND strain_token) additional, (direct OR strain_token) combined,
       (NOT direct AND NOT strain_token AND any_token) name_only FROM evidence;
CREATE UNIQUE INDEX legacy_key ON legacy(k);

-- Test the supplied original score artifacts separately, before joining them to the positive manifest.
CREATE TABLE raw AS
WITH method_rows(method,a,b,v) AS (
    SELECT 'FastANI',a,b,value FROM input_ani UNION ALL SELECT 'Mash',a,b,value FROM input_mash
    UNION ALL SELECT '16S',a,b,value FROM input_rna UNION ALL SELECT 'FastAAI',"#target",query,Jaccard FROM input_aai
)
SELECT method,min(a,b)||'||'||max(a,b) k,v FROM method_rows;
CREATE INDEX raw_key ON raw(method,k);
CREATE TABLE positive_scores AS
SELECT p.*, c.fastani, c.identity_16s, c.mash_distance, c.fastaai_jaccard
FROM legacy p JOIN core c ON c.pair_id=p.k;
CREATE TABLE fastani_strata AS
WITH strata(group_name,k) AS (
    SELECT 'all',k FROM legacy UNION ALL SELECT 'direct',k FROM legacy WHERE direct
    UNION ALL SELECT 'other',k FROM legacy WHERE NOT direct
    UNION ALL SELECT 'additional_129',k FROM legacy WHERE additional
    UNION ALL SELECT 'expanded',k FROM legacy WHERE combined
    UNION ALL SELECT 'outside_expanded',k FROM legacy WHERE NOT combined
)
SELECT group_name,count(*) pairs,count(v) reported,sum(v>=95) ge95,100.0*sum(v>=95)/count(v) rate
FROM strata LEFT JOIN raw ON method='FastANI' AND raw.k=strata.k GROUP BY group_name;

CREATE TABLE checks(metric TEXT PRIMARY KEY,measured, expected);
INSERT INTO checks VALUES
 ('manifest_genomes',(SELECT count(*) FROM manifest),30495),
 ('manifest_invalid_gca_version',(SELECT count(*) FROM manifest WHERE NOT rx_full('GCA_[0-9]{9}\.[0-9]+',accession)),0),
 ('taxonomy_rows',(SELECT count(*) FROM taxonomy),30495),('metadata_rows',(SELECT count(*) FROM metadata),30495),
 ('identical_accessions',(SELECT count(*) FROM taxa JOIN manifest USING(accession)),30495),
 ('species',(SELECT count(DISTINCT species) FROM taxa),21971),
 ('blank_species',(SELECT count(*) FROM taxa WHERE trim(species)=''),0),
 ('singleton_species',(SELECT count(*) FROM (SELECT species FROM taxa GROUP BY species HAVING count(*)=1)),16584),
 ('same_species_pairs',(SELECT count(*) FROM species_pairs),16402),
 ('potential_negative_pairs',(SELECT sum(n*(n-1)/2) FROM (SELECT count(*) n FROM taxa GROUP BY genus))-
    (SELECT sum(n*(n-1)/2) FROM (SELECT count(*) n FROM taxa GROUP BY genus,species)),1754127),
 ('core_pairs',(SELECT count(*) FROM core),1770529),
 ('core_noncanonical_key',(SELECT count(*) FROM core WHERE pair_id <> min(genome1,genome2)||'||'||max(genome1,genome2) OR genome1=genome2),0),
 ('core_positive_rows',(SELECT count(*) FROM core WHERE relationship_ncbi='same_species' AND y_ncbi='1'),16402),
 ('core_positive_matches_taxonomy',(SELECT count(*) FROM positive_scores),16402),
 ('core_negative_rows',(SELECT count(*) FROM core WHERE relationship_ncbi='same_genus_diff_species' AND y_ncbi='0'),1754127),
 ('core_valid_negative_keys',(SELECT count(*) FROM core c JOIN taxa x ON x.accession=c.genome1
               JOIN taxa y ON y.accession=c.genome2 WHERE c.y_ncbi='0' AND c.relationship_ncbi='same_genus_diff_species'
               AND x.genus=y.genus AND x.species<>y.species AND c.genus_eval=x.genus),1754127),
 ('raw_mash_positive_pairs',(SELECT count(*) FROM raw WHERE method='Mash'),16402),
 ('raw_mash_positive_intersection',(SELECT count(*) FROM raw JOIN species_pairs USING(k) WHERE method='Mash'),16402),
 ('core_positive_numeric_fastani',(SELECT count(fastani) FROM positive_scores),16393),
 ('core_positive_missing_fastani',(SELECT count(*) FROM positive_scores WHERE fastani IS NULL),9),
 ('raw_fastani_outside_manifest',(SELECT count(*) FROM raw r LEFT JOIN species_pairs p USING(k) WHERE method='FastANI' AND p.k IS NULL),0),
 ('raw_fastaai_outside_manifest',(SELECT count(*) FROM raw r LEFT JOIN species_pairs p USING(k) WHERE method='FastAAI' AND p.k IS NULL),0),
 ('raw_duplicate_in_manifest',(SELECT count(*) FROM (SELECT method,k FROM raw JOIN species_pairs USING(k) GROUP BY method,k HAVING count(*)<>1)),0),
 ('flag_biosample',(SELECT sum(same_bio) FROM legacy),68), ('flag_strain',(SELECT sum(same_label) FROM legacy),2889),
 ('flag_both',(SELECT sum(same_bio AND same_label) FROM legacy),63),
 ('legacy_direct',(SELECT sum(direct) FROM legacy),2894), ('legacy_extra',(SELECT sum(additional) FROM legacy),129),
 ('legacy_combined',(SELECT sum(combined) FROM legacy),3023), ('legacy_name_only',(SELECT sum(name_only) FROM legacy),738),
 ('raw_direct_ge95',(SELECT ge95 FROM fastani_strata WHERE group_name='direct'),2886),
 ('raw_direct_numeric',(SELECT reported FROM fastani_strata WHERE group_name='direct'),2891),
 ('raw_other_ge95',(SELECT ge95 FROM fastani_strata WHERE group_name='other'),12725),
 ('raw_other_numeric',(SELECT reported FROM fastani_strata WHERE group_name='other'),13502);
INSERT INTO checks
SELECT 'raw_core_disagreements_'||m.method, sum(r.v IS NOT CASE m.method
    WHEN '16S' THEN p.identity_16s WHEN 'FastANI' THEN p.fastani WHEN 'Mash' THEN p.mash_distance
    WHEN 'FastAAI' THEN p.fastaai_jaccard END),0
FROM positive_scores p CROSS JOIN (SELECT DISTINCT method FROM raw) m
LEFT JOIN raw r ON r.k=p.k AND r.method=m.method GROUP BY m.method;

CREATE TABLE results(metric TEXT PRIMARY KEY, measured);
INSERT INTO results VALUES
 ('raw_vsearch_outside_manifest',(SELECT count(*) FROM raw LEFT JOIN species_pairs USING(k) WHERE method='16S' AND species_pairs.k IS NULL)),
 ('direct_vs_other_pp',(SELECT rate FROM fastani_strata WHERE group_name='direct')-(SELECT rate FROM fastani_strata WHERE group_name='other')),
 ('overall_vs_other_pp',(SELECT rate FROM fastani_strata WHERE group_name='all')-(SELECT rate FROM fastani_strata WHERE group_name='other')),
 ('positive_mash_one',(SELECT count(*) FROM positive_scores WHERE mash_distance=1)),
 ('negative_mash_one',(SELECT count(*) FROM core WHERE y_ncbi='0' AND mash_distance=1)),
 ('positive_other_type',(SELECT sum(other_type) FROM legacy)),
 ('all_semantic_score_equal',(SELECT sum(measured)=0 FROM checks WHERE metric LIKE 'raw_core_disagreements_%'));
INSERT INTO results
WITH masks(group_name,k) AS (
  SELECT 'direct',k FROM legacy WHERE direct UNION ALL SELECT 'additional',k FROM legacy WHERE additional
  UNION ALL SELECT 'combined',k FROM legacy WHERE combined UNION ALL SELECT 'name_only',k FROM legacy WHERE name_only
  UNION ALL SELECT 'biosample',k FROM legacy WHERE same_bio),
ends AS (
  SELECT m.group_name,p.species,p.a accession FROM masks m JOIN species_pairs p USING(k)
  UNION ALL SELECT m.group_name,p.species,p.b FROM masks m JOIN species_pairs p USING(k))
SELECT group_name||'_genomes',count(DISTINCT accession) FROM ends GROUP BY group_name
UNION ALL SELECT group_name||'_species',count(DISTINCT species) FROM ends GROUP BY group_name;

-- AUDITED MASTER
CREATE UNIQUE INDEX master_keys ON master(accession_a,accession_b);
ALTER TABLE master ADD COLUMN canonical_key TEXT;
UPDATE master SET canonical_key=accession_a||'||'||accession_b;
CREATE UNIQUE INDEX master_core_key ON master(canonical_key);
INSERT INTO checks VALUES
 ('master_rows',(SELECT count(*) FROM master),16402),
 ('master_taxonomy_pair_match',(SELECT count(*) FROM master m JOIN legacy p ON p.a=m.accession_a AND p.b=m.accession_b
                                    AND p.species=m.original_species),16402),
 ('master_invalid_class',(SELECT count(*) FROM master WHERE primary_class NOT IN ('A','B','C','D','E','F')),0),
 ('master_lost_biosample',(SELECT count(*) FROM master m JOIN legacy p ON p.a=m.accession_a AND p.b=m.accession_b
                           WHERE (p.same_bio AND m.primary_class NOT IN ('A','B')) OR (NOT p.same_bio AND m.primary_class='B')),0),
 ('master_flag_mismatches',(SELECT count(*) FROM master m JOIN legacy p ON p.a=m.accession_a AND p.b=m.accession_b WHERE
       CAST(m.prior_direct AS INTEGER) IS NOT p.direct OR CAST(m.prior_extra_129 AS INTEGER) IS NOT p.additional
       OR CAST(m.prior_name_only AS INTEGER) IS NOT p.name_only OR CAST(m.prior_combined AS INTEGER) IS NOT p.combined
       OR CAST(m.same_biosample AS INTEGER) IS NOT p.same_bio OR CAST(m.same_reported_strain AS INTEGER) IS NOT p.same_label),0),
 ('master_score_disagreements',(SELECT count(*) FROM master m JOIN positive_scores p ON p.a=m.accession_a AND p.b=m.accession_b
                              WHERE m.fastani IS NOT p.fastani OR m.identity_16s IS NOT p.identity_16s
                                 OR m.mash_distance IS NOT p.mash_distance OR m.fastaai_jaccard IS NOT p.fastaai_jaccard),0);
INSERT INTO results SELECT 'class_'||primary_class,count(*) FROM master GROUP BY primary_class;

-- Confirm consistency across rows sharing an assembly and the idempotence of the representative map.
CREATE TABLE reps AS
SELECT accession_a acc, representative_a rep,confirmed_group_a lineage FROM master
UNION SELECT accession_b, representative_b,confirmed_group_b FROM master;
CREATE UNIQUE INDEX map_acc ON reps(acc);
INSERT INTO checks VALUES
 ('representatives_inconsistent',(SELECT count(*) FROM reps x LEFT JOIN reps y ON x.rep=y.acc WHERE y.rep IS NOT x.rep),0),
 ('groups_multiple_reps',(SELECT count(*) FROM (SELECT lineage FROM reps WHERE lineage<>'' GROUP BY lineage HAVING count(DISTINCT rep)>1)),0),
 ('unsupported_collapse',(SELECT count(*) FROM master WHERE primary_class NOT IN ('A','B','C') AND representative_a=representative_b),0),
 ('class_A_assembly_evidence',(SELECT count(*) FROM master d JOIN taxa a ON a.accession=d.accession_a JOIN taxa b ON b.accession=d.accession_b
          WHERE (d.primary_class='A')<>(a.accession=b.accession OR (a.gcf<>'' AND a.gcf=b.gcf))),0);
CREATE TABLE pair_mask(id INTEGER PRIMARY KEY, exclude_ab, exclude_abc, discard_rep, exclude_not_de);
INSERT INTO pair_mask
SELECT c.rowid,coalesce(d.primary_class IN ('A','B'),0),coalesce(d.primary_class IN ('A','B','C'),0),
       coalesce(r1.acc<>r1.rep,0) OR coalesce(r2.acc<>r2.rep,0),
       c.y_ncbi='1' AND coalesce(d.primary_class NOT IN ('D','E'),1)
FROM core c LEFT JOIN master d ON c.pair_id=d.canonical_key
LEFT JOIN reps r1 ON r1.acc=c.genome1 LEFT JOIN reps r2 ON r2.acc=c.genome2;

-- SCENARIO QUERY
-- Original NCBI intended population, original score directions, and per-method genera with both classes.
-- Distance one is unrecovered. No FastAAI fixed cutoff is defined. This one query is called with
-- each OBSERVED method and retained population. Score histograms preserve ties for AUC and AP.
WITH selected AS MATERIALIZED (
    SELECT c.genus_eval genus, CAST(c.y_ncbi AS INTEGER) y,
           CASE :method WHEN '16S' THEN c.identity_16s WHEN 'FastANI' THEN c.fastani
             WHEN 'Mash' THEN CASE WHEN c.mash_distance<1 THEN -c.mash_distance END
             WHEN 'FastAAI/Jaccard' THEN c.fastaai_jaccard END oriented
    FROM core c JOIN pair_mask m ON m.id=c.rowid
    WHERE CASE :scenario WHEN 'Original' THEN 1 WHEN 'Exclude A+B pairs' THEN NOT m.exclude_ab
          WHEN 'Exclude A+B+C pairs' THEN NOT m.exclude_abc WHEN 'One representative' THEN NOT m.discard_rep
          WHEN 'Representatives; D/E positives' THEN NOT m.discard_rep AND NOT m.exclude_not_de END
), eligible AS MATERIALIZED (
    SELECT genus FROM selected WHERE oriented IS NOT NULL AND genus<>'' GROUP BY genus HAVING min(y)=0 AND max(y)=1
), hist AS (
    SELECT oriented,sum(y) p,sum(1-y) n FROM selected JOIN eligible USING(genus) WHERE oriented IS NOT NULL GROUP BY oriented
), cum AS (
    SELECT *, sum(p) OVER (ORDER BY oriented DESC) up, sum(n) OVER (ORDER BY oriented DESC) un,
      sum(p) OVER () Ptot, sum(n) OVER () Ntot FROM hist
), totals AS (
    SELECT sum(y) intended_ss,sum(1-y) intended_sgds,
       sum(y) FILTER (WHERE oriented IS NOT NULL) recovered_ss,
       sum(1-y) FILTER (WHERE oriented IS NOT NULL) recovered_sgds FROM selected
), counted AS (
    SELECT max(Ptot) eligible_ss, max(Ntot) eligible_sgds,
       sum(1.0*p*(Ntot-un+n*0.5))/(max(Ptot)*max(Ntot)) roc_auc,
       sum(1.0*p*up/(up+un))/max(Ptot) ap,
       sum(CASE WHEN :cut IS NOT NULL THEN (oriented>=:cut)*p END) tp,
       sum(CASE WHEN :cut IS NOT NULL THEN (oriented>=:cut)*n END) fp
    FROM cum
)
SELECT :scenario scenario,:method method,totals.*,
       (SELECT count(*) FROM eligible) eligible_genera,eligible_ss,eligible_sgds,roc_auc,ap,tp,fp
FROM totals CROSS JOIN counted
