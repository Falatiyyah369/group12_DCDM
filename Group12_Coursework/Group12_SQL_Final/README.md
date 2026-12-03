# Group 12 final MySQL handover

This package uses `merged_clean_final_version.csv` from `Group12_cleaning_team_final(2).R`. The final export has 28,055 rows and 28,055 distinct analysis IDs. This revision updates the allele values and four selected source filenames.

1. Run `database/Group12_SQL_final.sql` in one MySQL connection with stop-on-error execution. It creates `group12_dcdm_final_v2`. If the schema already exists, the script skips the restore.
2. Run `queries/Group12_final_checks.sql` to check the row counts, parameter coverage, six phenotype groups, the Others category, and example LacZ counts.
3. Use `queries/Group12_four_genotype_examples.sql` and `queries/Group12_Eaf1_example.sql` to reproduce the appendix. The reusable query template is `queries/group12_collaborator_queries.sql`.
4. For Shiny, use the regenerated `appendix/results.csv` and `appendix/groups.csv`. Point the app to those files using paths relative to its working directory. The combined summary and procedure details are in `appendix/summary.csv` and `appendix/procedures.csv`. A result can belong to multiple phenotype groups. Results without a group mapping appear as `Others`. In `summary.csv`, `grouped_results` counts results assigned to at least one of the six phenotype groups.

The original parameter ID is in `source_parameter_id`. The staging table also preserves the cleaned parameter ID from R. In the result table, `parameter_id` is the verified course reference link. IMPReSS links are stored separately. LacZ keeps `No data` and `tissue not available` as text values.

In the example queries, St14 and Krtap17-1 keep both allele spellings present in the cleaned input for the selected cohort. The appendix reports the spelling stored for each result.

The `dedup_log` and the tables with `before_*` or `pre_review` names record earlier review stages. For final counts, use the R summary (60 identical rows removed, followed by 11 listed source files) and the final SQL checks.

The optional scripts in `build_reference/` show how the previous `group12_dcdm_final` snapshot was refreshed. To replay them, select that schema in a separate test instance, then run `01_final_stage.sql` and `02_refresh.sql` in one connection. The restore in `database/` is sufficient for normal use.
