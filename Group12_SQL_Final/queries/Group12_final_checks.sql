USE group12_dcdm_final_v2;

SELECT COUNT(*) AS result_rows,
       COUNT(DISTINCT analysis_id) AS analysis_ids,
       COUNT(p_value) AS numeric_p_values,
       SUM(p_value IS NULL) AS missing_p_values,
       SUM(analysis_id_conflict) AS rows_with_repeated_ids,
       SUM(analysis_id_anomaly) AS originally_flagged_id_rows
FROM phenotype_result;

SELECT COUNT(*) AS result_rows,
       COUNT(r.parameter_id) AS course_matches,
       COUNT(m.result_id) AS official_matches,
       SUM(r.source_parameter_id IS NULL) AS missing_source_ids,
       SUM(r.source_parameter_id IS NOT NULL AND r.parameter_id IS NULL
           AND m.result_id IS NULL) AS unresolved_source_ids
FROM phenotype_result AS r
LEFT JOIN phenotype_result_impress_match AS m ON m.result_id = r.result_id;

SELECT g.group_name, COUNT(DISTINCT m.parameter_id) AS parameter_count,
       COUNT(DISTINCT r.result_id) AS result_count
FROM parameter_group AS g
JOIN parameter_group_map AS m ON m.group_id = g.group_id
LEFT JOIN phenotype_result AS r ON r.parameter_id = m.parameter_id
GROUP BY g.group_name
UNION ALL
SELECT 'Others', COUNT(DISTINCT r.parameter_id), COUNT(*)
FROM phenotype_result AS r
WHERE NOT EXISTS (
    SELECT 1 FROM parameter_group_map AS m WHERE m.parameter_id = r.parameter_id
)
ORDER BY group_name;

SELECT COUNT(DISTINCT r.result_id) AS results_in_at_least_one_group
FROM phenotype_result AS r
JOIN parameter_group_map AS m ON m.parameter_id = r.parameter_id;

-- The same three categories can be checked separately for each LacZ tissue.
SELECT COUNT(*) AS total,
       SUM(lacz_liver IS NULL) AS missing_value,
       SUM(lacz_liver = 'No data') AS no_data,
       SUM(lacz_liver = 'tissue not available') AS tissue_not_available
FROM phenotype_result;
