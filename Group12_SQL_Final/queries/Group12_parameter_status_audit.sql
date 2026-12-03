-- Read-only parameter audit for the final database, including IMPReSS links.
USE group12_dcdm_final_v2;

-- 1. Each original ID and the verified official prefix, preserving its spelling.
SELECT MIN(r.source_parameter_id) AS source_parameter_id,
       SUBSTRING_INDEX(m.impress_parameter_id, '_', 1) AS verified_prefix,
       m.impress_parameter_id,
       'official_mapped' AS review_status,
       COUNT(*) AS result_rows
FROM phenotype_result AS r
JOIN phenotype_result_impress_match AS m ON m.result_id = r.result_id
WHERE r.source_parameter_id IS NOT NULL AND r.parameter_id IS NULL
GROUP BY BINARY r.source_parameter_id, verified_prefix, m.impress_parameter_id
ORDER BY result_rows DESC, source_parameter_id, m.impress_parameter_id;

-- 2. Official prefix coverage, including distinct source IDs and official IDs.
SELECT SUBSTRING_INDEX(m.impress_parameter_id, '_', 1) AS verified_prefix,
       COUNT(*) AS result_rows,
       COUNT(DISTINCT BINARY r.source_parameter_id) AS distinct_source_ids,
       COUNT(DISTINCT m.impress_parameter_id) AS distinct_official_ids
FROM phenotype_result AS r
JOIN phenotype_result_impress_match AS m ON m.result_id = r.result_id
WHERE r.source_parameter_id IS NOT NULL AND r.parameter_id IS NULL
GROUP BY verified_prefix
ORDER BY result_rows DESC, verified_prefix;

-- 3. Show the current course-unmatched and official coverage counts.
SELECT COUNT(*) AS unmatched_in_course_reference,
       COUNT(m.result_id) AS official_mapped,
       COUNT(*) - COUNT(m.result_id) AS without_verified_official_match,
       COUNT(DISTINCT BINARY r.source_parameter_id) AS distinct_source_ids
FROM phenotype_result AS r
LEFT JOIN phenotype_result_impress_match AS m ON m.result_id = r.result_id
WHERE r.source_parameter_id IS NOT NULL AND r.parameter_id IS NULL;

-- 4. Missing ID distribution and absolute counts in the whole snapshot.
SELECT COUNT(*) AS missing_source_id,
       COUNT(DISTINCT r.analysis_id) AS distinct_analysis_ids,
       COUNT(DISTINCT r.source_file) AS distinct_source_files,
       COUNT(DISTINCT r.gene_accession_id) AS distinct_mouse_genes,
       SUM(r.source_file REGEXP '_[0-9]+[.]csv$') AS numbered_suffix_files
FROM phenotype_result AS r
WHERE r.source_parameter_id IS NULL;

SELECT COALESCE(r.mouse_life_stage, 'NULL') AS life_stage,
       SUM(r.source_parameter_id IS NULL) AS missing_source_id,
       COUNT(*) AS all_results,
       ROUND(100.0 * SUM(r.source_parameter_id IS NULL) / COUNT(*), 2) AS pct_missing
FROM phenotype_result AS r
GROUP BY life_stage
ORDER BY missing_source_id DESC, life_stage;

SELECT r.gene_accession_id, MAX(r.source_gene_symbol) AS source_gene_symbol,
       COUNT(*) AS missing_source_id
FROM phenotype_result AS r
WHERE r.source_parameter_id IS NULL
GROUP BY r.gene_accession_id
ORDER BY missing_source_id DESC, r.gene_accession_id
LIMIT 8;

-- 5. Collaborator lookup. Filter by MGI ID if needed, or uncomment the
-- missing-ID filter to inspect those 286 results alone.
SELECT r.result_id, r.analysis_id, r.gene_accession_id, r.source_file,
       r.source_parameter_id, r.parameter_id AS course_parameter_id,
       p.impress_parameter_id, COALESCE(p.parameter_name, r.source_parameter_name) AS parameter_name,
       r.p_value,
       CASE
           WHEN r.source_parameter_id IS NULL THEN 'Missing source parameter ID'
           WHEN r.parameter_id IS NOT NULL THEN 'Course parameter matched'
           WHEN m.result_id IS NOT NULL THEN 'Official parameter matched'
           ELSE 'Parameter unmatched'
       END AS parameter_status
FROM phenotype_result AS r
LEFT JOIN phenotype_result_impress_match AS m ON m.result_id = r.result_id
LEFT JOIN impress_parameter_reference AS p ON p.impress_parameter_id = m.impress_parameter_id
-- WHERE r.source_parameter_id IS NULL
ORDER BY r.result_id;
