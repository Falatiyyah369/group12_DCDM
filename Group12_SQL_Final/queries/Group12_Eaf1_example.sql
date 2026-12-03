USE group12_dcdm_final_v2;

-- Group 12: read-only collaborator queries for MySQL.
-- Example: Eaf1. To select another genotype, replace the gene MGI,
-- allele symbol and strain in queries 1–3, and the gene MGI in queries 4–6.
-- The IN list includes the same allele with a single trailing space.
-- Output retains source spellings and review flags.
-- LEFT JOIN keeps the selected result or gene even if the linked value is missing.
-- ORDER BY decides the display order.

-- 1. All IMPC results for the selected allele and strain. One row per result_id.
SELECT g.gene_symbol AS database_gene_symbol, r.*
FROM phenotype_result AS r
JOIN gene AS g ON g.gene_accession_id = r.gene_accession_id
WHERE r.gene_accession_id = 'MGI:1921677'
  AND r.allele_symbol IN ('Eaf1<tm1b(EUCOMM)Wtsi>', 'Eaf1<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NTac'
ORDER BY r.result_id;

-- 2. Parameter group memberships. A result can have multiple groups.
-- Others covers results without a mapping to the six phenotype groups.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       COALESCE(pg.group_name, 'Others') AS group_name
FROM phenotype_result AS r
LEFT JOIN parameter_group_map AS gm ON gm.parameter_id = r.parameter_id
LEFT JOIN parameter_group AS pg ON pg.group_id = gm.group_id
WHERE r.gene_accession_id = 'MGI:1921677'
  AND r.allele_symbol IN ('Eaf1<tm1b(EUCOMM)Wtsi>', 'Eaf1<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NTac'
ORDER BY r.result_id, pg.group_name;

-- 3. Reference procedures for each matched stable parameter ID.
-- The result table does not specify an original parameter number.
-- Keep all reference rows and use result_id to join to query 1.
SELECT r.gene_accession_id, r.result_id, r.parameter_id,
       ep.procedure_name, ep.impc_parameter_orig_id,
       ep.reference_parameter_name, ep.reference_parameter_description
FROM phenotype_result AS r
LEFT JOIN experiment_procedure AS ep ON ep.parameter_id = r.parameter_id
WHERE r.gene_accession_id = 'MGI:1921677'
  AND r.allele_symbol IN ('Eaf1<tm1b(EUCOMM)Wtsi>', 'Eaf1<tm1b(EUCOMM)Wtsi> ')
  AND r.strain_name = 'C57BL/6NTac'
ORDER BY r.result_id, ep.procedure_name, ep.impc_parameter_orig_id;

-- 4. Disease annotations at mouse-gene level.
-- A gene association does not establish a link to the selected IMPC genotype.
SELECT g.gene_accession_id, hgd.source_row, hgd.hgnc_id, hgd.entrez_id,
       hgd.source_human_gene_symbol, d.doid, d.disease_name
FROM gene AS g
LEFT JOIN human_gene_disease AS hgd
  ON hgd.mouse_gene_mgi_id = g.gene_accession_id
LEFT JOIN disease AS d ON d.doid = hgd.doid
WHERE g.gene_accession_id = 'MGI:1921677'
ORDER BY d.doid, hgd.source_row;

-- 5. Bespoke mammalian phenotype terms linked to the mouse gene.
-- A non-NULL assoc_id with a NULL mp_id is a source association without an MP term.
SELECT g.gene_accession_id, h.assoc_id, h.source_row, h.entrez_id,
       h.source_human_symbol, h.source_mouse_symbol, mp.mp_id, mp.mp_name
FROM gene AS g
LEFT JOIN hp_association AS h ON h.mgi_id = g.gene_accession_id
LEFT JOIN hp_association_mp AS hm ON hm.assoc_id = h.assoc_id
LEFT JOIN mammalian_phenotype AS mp ON mp.mp_id = hm.mp_id
WHERE g.gene_accession_id = 'MGI:1921677'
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
WHERE g.gene_accession_id = 'MGI:1921677'
ORDER BY eg.ensembl_gene_id, t.transcript_stable_id, te.exon_rank;
