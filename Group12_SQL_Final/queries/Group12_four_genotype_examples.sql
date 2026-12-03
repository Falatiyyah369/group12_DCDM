USE group12_dcdm_final_v2;

-- Group 12 | Six read-only queries for each of the four report genotype examples.
-- Eaf1 is an additional example in the CSV appendix.

-- Gabrr2 | MGI:95626
-- 1. All IMPC results for the selected allele and strain. One row per result_id.
SELECT g.gene_symbol AS database_gene_symbol, r.*
FROM phenotype_result AS r
JOIN gene AS g ON g.gene_accession_id = r.gene_accession_id
WHERE r.gene_accession_id = 'MGI:95626'
  AND r.allele_symbol IN ('Gabrr2<tm1b(KOMP)Wtsi>', 'Gabrr2<tm1b(KOMP)Wtsi> ')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id;

-- 2. Parameter group memberships. A result can have multiple groups.
-- Others covers results without a mapping to the six phenotype groups.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       COALESCE(pg.group_name, 'Others') AS group_name
FROM phenotype_result AS r
LEFT JOIN parameter_group_map AS gm ON gm.parameter_id = r.parameter_id
LEFT JOIN parameter_group AS pg ON pg.group_id = gm.group_id
WHERE r.gene_accession_id = 'MGI:95626'
  AND r.allele_symbol IN ('Gabrr2<tm1b(KOMP)Wtsi>', 'Gabrr2<tm1b(KOMP)Wtsi> ')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, pg.group_name;

-- 3. Reference procedures for each matched stable parameter ID.
-- The result table does not specify an original parameter number.
-- Keep all reference rows and use result_id to join to query 1.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       ep.procedure_name, ep.impc_parameter_orig_id,
       ep.reference_parameter_name, ep.reference_parameter_description
FROM phenotype_result AS r
LEFT JOIN experiment_procedure AS ep ON ep.parameter_id = r.parameter_id
WHERE r.gene_accession_id = 'MGI:95626'
  AND r.allele_symbol IN ('Gabrr2<tm1b(KOMP)Wtsi>', 'Gabrr2<tm1b(KOMP)Wtsi> ')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, ep.procedure_name, ep.impc_parameter_orig_id;

-- 4. Disease annotations at mouse-gene level.
-- A gene association does not establish a link to the selected IMPC genotype.
SELECT g.gene_accession_id, hgd.source_row, hgd.hgnc_id, hgd.entrez_id,
       hgd.source_human_gene_symbol, d.doid, d.disease_name
FROM gene AS g
LEFT JOIN human_gene_disease AS hgd
  ON hgd.mouse_gene_mgi_id = g.gene_accession_id
LEFT JOIN disease AS d ON d.doid = hgd.doid
WHERE g.gene_accession_id = 'MGI:95626'
ORDER BY d.doid, hgd.source_row;

-- 5. Bespoke mammalian phenotype terms linked to the mouse gene.
-- A non-NULL assoc_id with a NULL mp_id is a source association without an MP term.
SELECT g.gene_accession_id, h.assoc_id, h.source_row, h.entrez_id,
       h.source_human_symbol, h.source_mouse_symbol, mp.mp_id, mp.mp_name
FROM gene AS g
LEFT JOIN hp_association AS h ON h.mgi_id = g.gene_accession_id
LEFT JOIN hp_association_mp AS hm ON hm.assoc_id = h.assoc_id
LEFT JOIN mammalian_phenotype AS mp ON mp.mp_id = hm.mp_id
WHERE g.gene_accession_id = 'MGI:95626'
ORDER BY h.source_row, mp.mp_id;

-- 6. Optional bespoke chromosome 4 details.
-- A NULL Ensembl ID means there is no match in this chromosome 4 resource.
SELECT g.gene_accession_id, eg.ensembl_gene_id, eg.chromosome,
       t.transcript_stable_id, te.exon_rank, e.exon_stable_id, e.start_bp, e.end_bp
FROM gene AS g
LEFT JOIN ensembl_gene AS eg ON eg.mgi_id = g.gene_accession_id
LEFT JOIN transcript AS t ON t.ensembl_gene_id = eg.ensembl_gene_id
LEFT JOIN transcript_exon AS te ON te.transcript_stable_id = t.transcript_stable_id
LEFT JOIN exon AS e ON e.exon_stable_id = te.exon_stable_id
WHERE g.gene_accession_id = 'MGI:95626'
ORDER BY eg.ensembl_gene_id, t.transcript_stable_id, te.exon_rank;

-- Lrrc49 | MGI:2442689
-- 1. All IMPC results for the selected allele and strain. One row per result_id.
SELECT g.gene_symbol AS database_gene_symbol, r.*
FROM phenotype_result AS r
JOIN gene AS g ON g.gene_accession_id = r.gene_accession_id
WHERE r.gene_accession_id = 'MGI:2442689'
  AND r.allele_symbol IN ('Lrrc49<tm1b(EUCOMM)Wtsi>', 'Lrrc49<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NJ'
ORDER BY r.result_id;

-- 2. Parameter group memberships. A result can have multiple groups.
-- Others covers results without a mapping to the six phenotype groups.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       COALESCE(pg.group_name, 'Others') AS group_name
FROM phenotype_result AS r
LEFT JOIN parameter_group_map AS gm ON gm.parameter_id = r.parameter_id
LEFT JOIN parameter_group AS pg ON pg.group_id = gm.group_id
WHERE r.gene_accession_id = 'MGI:2442689'
  AND r.allele_symbol IN ('Lrrc49<tm1b(EUCOMM)Wtsi>', 'Lrrc49<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NJ'
ORDER BY r.result_id, pg.group_name;

-- 3. Reference procedures for each matched stable parameter ID.
-- The result table does not specify an original parameter number.
-- Keep all reference rows and use result_id to join to query 1.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       ep.procedure_name, ep.impc_parameter_orig_id,
       ep.reference_parameter_name, ep.reference_parameter_description
FROM phenotype_result AS r
LEFT JOIN experiment_procedure AS ep ON ep.parameter_id = r.parameter_id
WHERE r.gene_accession_id = 'MGI:2442689'
  AND r.allele_symbol IN ('Lrrc49<tm1b(EUCOMM)Wtsi>', 'Lrrc49<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NJ'
ORDER BY r.result_id, ep.procedure_name, ep.impc_parameter_orig_id;

-- 4. Disease annotations at mouse-gene level.
-- A gene association does not establish a link to the selected IMPC genotype.
SELECT g.gene_accession_id, hgd.source_row, hgd.hgnc_id, hgd.entrez_id,
       hgd.source_human_gene_symbol, d.doid, d.disease_name
FROM gene AS g
LEFT JOIN human_gene_disease AS hgd
  ON hgd.mouse_gene_mgi_id = g.gene_accession_id
LEFT JOIN disease AS d ON d.doid = hgd.doid
WHERE g.gene_accession_id = 'MGI:2442689'
ORDER BY d.doid, hgd.source_row;

-- 5. Bespoke mammalian phenotype terms linked to the mouse gene.
-- A non-NULL assoc_id with a NULL mp_id is a source association without an MP term.
SELECT g.gene_accession_id, h.assoc_id, h.source_row, h.entrez_id,
       h.source_human_symbol, h.source_mouse_symbol, mp.mp_id, mp.mp_name
FROM gene AS g
LEFT JOIN hp_association AS h ON h.mgi_id = g.gene_accession_id
LEFT JOIN hp_association_mp AS hm ON hm.assoc_id = h.assoc_id
LEFT JOIN mammalian_phenotype AS mp ON mp.mp_id = hm.mp_id
WHERE g.gene_accession_id = 'MGI:2442689'
ORDER BY h.source_row, mp.mp_id;

-- 6. Optional bespoke chromosome 4 details.
-- A NULL Ensembl ID means there is no match in this chromosome 4 resource.
SELECT g.gene_accession_id, eg.ensembl_gene_id, eg.chromosome,
       t.transcript_stable_id, te.exon_rank, e.exon_stable_id, e.start_bp, e.end_bp
FROM gene AS g
LEFT JOIN ensembl_gene AS eg ON eg.mgi_id = g.gene_accession_id
LEFT JOIN transcript AS t ON t.ensembl_gene_id = eg.ensembl_gene_id
LEFT JOIN transcript_exon AS te ON te.transcript_stable_id = t.transcript_stable_id
LEFT JOIN exon AS e ON e.exon_stable_id = te.exon_stable_id
WHERE g.gene_accession_id = 'MGI:2442689'
ORDER BY eg.ensembl_gene_id, t.transcript_stable_id, te.exon_rank;

-- St14 | MGI:1338881
-- Both allele spellings occur in the cleaned CSV for this example.
-- 1. All IMPC results for the selected allele and strain. One row per result_id.
SELECT g.gene_symbol AS database_gene_symbol, r.*
FROM phenotype_result AS r
JOIN gene AS g ON g.gene_accession_id = r.gene_accession_id
WHERE r.gene_accession_id = 'MGI:1338881'
  AND r.allele_symbol IN ('St14<tm1.1(KOMP)Vlcg>', 'St14<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id;

-- 2. Parameter group memberships. A result can have multiple groups.
-- Others covers results without a mapping to the six phenotype groups.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       COALESCE(pg.group_name, 'Others') AS group_name
FROM phenotype_result AS r
LEFT JOIN parameter_group_map AS gm ON gm.parameter_id = r.parameter_id
LEFT JOIN parameter_group AS pg ON pg.group_id = gm.group_id
WHERE r.gene_accession_id = 'MGI:1338881'
  AND r.allele_symbol IN ('St14<tm1.1(KOMP)Vlcg>', 'St14<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, pg.group_name;

-- 3. Reference procedures for each matched stable parameter ID.
-- The result table does not specify an original parameter number.
-- Keep all reference rows and use result_id to join to query 1.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       ep.procedure_name, ep.impc_parameter_orig_id,
       ep.reference_parameter_name, ep.reference_parameter_description
FROM phenotype_result AS r
LEFT JOIN experiment_procedure AS ep ON ep.parameter_id = r.parameter_id
WHERE r.gene_accession_id = 'MGI:1338881'
  AND r.allele_symbol IN ('St14<tm1.1(KOMP)Vlcg>', 'St14<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, ep.procedure_name, ep.impc_parameter_orig_id;

-- 4. Disease annotations at mouse-gene level.
-- A gene association does not establish a link to the selected IMPC genotype.
SELECT g.gene_accession_id, hgd.source_row, hgd.hgnc_id, hgd.entrez_id,
       hgd.source_human_gene_symbol, d.doid, d.disease_name
FROM gene AS g
LEFT JOIN human_gene_disease AS hgd
  ON hgd.mouse_gene_mgi_id = g.gene_accession_id
LEFT JOIN disease AS d ON d.doid = hgd.doid
WHERE g.gene_accession_id = 'MGI:1338881'
ORDER BY d.doid, hgd.source_row;

-- 5. Bespoke mammalian phenotype terms linked to the mouse gene.
-- A non-NULL assoc_id with a NULL mp_id is a source association without an MP term.
SELECT g.gene_accession_id, h.assoc_id, h.source_row, h.entrez_id,
       h.source_human_symbol, h.source_mouse_symbol, mp.mp_id, mp.mp_name
FROM gene AS g
LEFT JOIN hp_association AS h ON h.mgi_id = g.gene_accession_id
LEFT JOIN hp_association_mp AS hm ON hm.assoc_id = h.assoc_id
LEFT JOIN mammalian_phenotype AS mp ON mp.mp_id = hm.mp_id
WHERE g.gene_accession_id = 'MGI:1338881'
ORDER BY h.source_row, mp.mp_id;

-- 6. Optional bespoke chromosome 4 details.
-- A NULL Ensembl ID means there is no match in this chromosome 4 resource.
SELECT g.gene_accession_id, eg.ensembl_gene_id, eg.chromosome,
       t.transcript_stable_id, te.exon_rank, e.exon_stable_id, e.start_bp, e.end_bp
FROM gene AS g
LEFT JOIN ensembl_gene AS eg ON eg.mgi_id = g.gene_accession_id
LEFT JOIN transcript AS t ON t.ensembl_gene_id = eg.ensembl_gene_id
LEFT JOIN transcript_exon AS te ON te.transcript_stable_id = t.transcript_stable_id
LEFT JOIN exon AS e ON e.exon_stable_id = te.exon_stable_id
WHERE g.gene_accession_id = 'MGI:1338881'
ORDER BY eg.ensembl_gene_id, t.transcript_stable_id, te.exon_rank;

-- Krtap17-1 | MGI:1925164
-- Both allele spellings occur in the cleaned CSV for this example.
-- 1. All IMPC results for the selected allele and strain. One row per result_id.
SELECT g.gene_symbol AS database_gene_symbol, r.*
FROM phenotype_result AS r
JOIN gene AS g ON g.gene_accession_id = r.gene_accession_id
WHERE r.gene_accession_id = 'MGI:1925164'
  AND r.allele_symbol IN ('Krtap171<tm1.1(KOMP)Vlcg>', 'Krtap171<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id;

-- 2. Parameter group memberships. A result can have multiple groups.
-- Others covers results without a mapping to the six phenotype groups.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       COALESCE(pg.group_name, 'Others') AS group_name
FROM phenotype_result AS r
LEFT JOIN parameter_group_map AS gm ON gm.parameter_id = r.parameter_id
LEFT JOIN parameter_group AS pg ON pg.group_id = gm.group_id
WHERE r.gene_accession_id = 'MGI:1925164'
  AND r.allele_symbol IN ('Krtap171<tm1.1(KOMP)Vlcg>', 'Krtap171<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, pg.group_name;

-- 3. Reference procedures for each matched stable parameter ID.
-- The result table does not specify an original parameter number.
-- Keep all reference rows and use result_id to join to query 1.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       ep.procedure_name, ep.impc_parameter_orig_id,
       ep.reference_parameter_name, ep.reference_parameter_description
FROM phenotype_result AS r
LEFT JOIN experiment_procedure AS ep ON ep.parameter_id = r.parameter_id
WHERE r.gene_accession_id = 'MGI:1925164'
  AND r.allele_symbol IN ('Krtap171<tm1.1(KOMP)Vlcg>', 'Krtap171<tm11(KOMP)Vlcg>')
  AND r.strain_name = 'C57BL/6NCrl'
ORDER BY r.result_id, ep.procedure_name, ep.impc_parameter_orig_id;

-- 4. Disease annotations at mouse-gene level.
-- A gene association does not establish a link to the selected IMPC genotype.
SELECT g.gene_accession_id, hgd.source_row, hgd.hgnc_id, hgd.entrez_id,
       hgd.source_human_gene_symbol, d.doid, d.disease_name
FROM gene AS g
LEFT JOIN human_gene_disease AS hgd
  ON hgd.mouse_gene_mgi_id = g.gene_accession_id
LEFT JOIN disease AS d ON d.doid = hgd.doid
WHERE g.gene_accession_id = 'MGI:1925164'
ORDER BY d.doid, hgd.source_row;

-- 5. Bespoke mammalian phenotype terms linked to the mouse gene.
-- A non-NULL assoc_id with a NULL mp_id is a source association without an MP term.
SELECT g.gene_accession_id, h.assoc_id, h.source_row, h.entrez_id,
       h.source_human_symbol, h.source_mouse_symbol, mp.mp_id, mp.mp_name
FROM gene AS g
LEFT JOIN hp_association AS h ON h.mgi_id = g.gene_accession_id
LEFT JOIN hp_association_mp AS hm ON hm.assoc_id = h.assoc_id
LEFT JOIN mammalian_phenotype AS mp ON mp.mp_id = hm.mp_id
WHERE g.gene_accession_id = 'MGI:1925164'
ORDER BY h.source_row, mp.mp_id;

-- 6. Optional bespoke chromosome 4 details.
-- A NULL Ensembl ID means there is no match in this chromosome 4 resource.
SELECT g.gene_accession_id, eg.ensembl_gene_id, eg.chromosome,
       t.transcript_stable_id, te.exon_rank, e.exon_stable_id, e.start_bp, e.end_bp
FROM gene AS g
LEFT JOIN ensembl_gene AS eg ON eg.mgi_id = g.gene_accession_id
LEFT JOIN transcript AS t ON t.ensembl_gene_id = eg.ensembl_gene_id
LEFT JOIN transcript_exon AS te ON te.transcript_stable_id = t.transcript_stable_id
LEFT JOIN exon AS e ON e.exon_stable_id = te.exon_stable_id
WHERE g.gene_accession_id = 'MGI:1925164'
ORDER BY eg.ensembl_gene_id, t.transcript_stable_id, te.exon_rank;
