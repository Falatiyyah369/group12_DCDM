-- Run after 01_final_stage.sql on an isolated copy of the previous final schema.
-- The new CSV uses the same unique analysis IDs. Keep their existing result IDs
-- and verified parameter links while updating the selected source records.
CREATE TEMPORARY TABLE refresh_guard (ok INT NOT NULL CHECK (ok = 1));

INSERT INTO refresh_guard
SELECT COUNT(*) = 28055 AND COUNT(DISTINCT source_file) = 28055
FROM final_input;

INSERT INTO refresh_guard
SELECT COUNT(*) = 28055 AND COUNT(DISTINCT analysis_id) = 28055
FROM phenotype_result;

INSERT INTO refresh_guard
SELECT COUNT(*) = 28055 AND COUNT(DISTINCT analysis_id) = 28055
FROM stg_results;

INSERT INTO refresh_guard
SELECT COUNT(*) = 28055
FROM final_input AS v
JOIN stg_results AS s USING (analysis_id)
JOIN phenotype_result AS r USING (analysis_id)
WHERE BINARY v.gene_accession_id = BINARY r.gene_accession_id
  AND BINARY v.parameter_stable_id <=> BINARY s.parameter_stable_id
  AND BINARY v.parameter_name <=> BINARY s.parameter_name;

START TRANSACTION;

UPDATE stg_results AS s
JOIN final_input AS v USING (analysis_id)
SET s.allele_symbol = v.allele_symbol,
    s.source_file = v.source_file,
    s.source_parameter_id = v.source_parameter_id;

UPDATE phenotype_result AS r
JOIN final_input AS v USING (analysis_id)
SET r.allele_symbol = v.allele_symbol,
    r.source_file = v.source_file,
    r.source_parameter_id = v.source_parameter_id;

COMMIT;
