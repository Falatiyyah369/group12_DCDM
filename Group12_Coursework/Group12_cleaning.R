# Revised data cleaning for Group 12.
# Combine the original Group 12 CSV files, then clean the merged data.
# Open this script in RStudio, check the paths below, then click Source.
# The script writes CSV files to the project outputs directory.
#set your directory
# Install dplyr once before running this script if needed.
library(dplyr)

raw_folder <- "group12_data"
parameter_file <- "IMPC_parameter_description.txt"
output_folder <- "outputs"

# Create the output directory before exporting CSV files.
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(output_folder))

#select the 20 columns we need
selected_columns <- c("gene_accession_id", "gene_symbol", "allele_symbol", "strain_name",
                      "parameter_stable_id", "p_value", "parameter_name",
                      "mouse_life_stage", "lacz_blood", "lacz_brain", "lacz_colon",
                      "lacz_eye", "lacz_heart", "lacz_kidney", "lacz_liver", "lacz_lung", 
                      "lacz_skeletal_muscle", "lacz_skin", "lacz_vascular_system", "analysis_id")


# read the CSV files and combine them
file_list <- list.files(raw_folder, pattern = "\\.csv$", full.names = TRUE)
stopifnot(length(file_list) > 0)

raw_records <- lapply(seq_along(file_list), function(i) {
  file <- file_list[i]
  
  if (i %% 100 == 0 || i == 1) {
    cat("Processing file", i, "of", length(file_list), "\n")
    flush.console()
  }
  
  lines <- readLines(file, warn = FALSE)
  line_has_field <- grepl('^"[^"]+",', lines)
  field_names <- sub('^"([^"]+)",.*$', '\\1', lines[line_has_field])
  field_values <- sub('^"[^"]+",', '', lines[line_has_field])
  quoted_value <- grepl('^".*"$', field_values) 

  #leave some lines for review later & missing fields keep as NA
  #when a closing quote is missing, keep the available text and flag the row
  field_values <- sub('^"', '', field_values)
  field_values <- sub('"$', '', field_values)
  field_values <- gsub('""', '"', field_values, fixed = TRUE)
  field_values[field_values %in% c("", "NA")] <- NA_character_

  values <- setNames(field_values, field_names)
  row <- as.data.frame(as.list(unname(values[selected_columns])),
                       stringsAsFactors = FALSE)
  
  names(row) <- selected_columns
  # Keep the filename for tracing records back to their source.
  row$source_file <- basename(file)

  review <- data.frame(
    source_file = row$source_file,
    malformed_lines = sum(!line_has_field & trimws(lines) != ""),
    incomplete_quotes = sum(!quoted_value & !is.na(field_values)),
    missing_fields = sum(!(selected_columns %in% field_names)),
    duplicate_fields = sum(duplicated(field_names))
  )
  list(row = row, review = review)
})

merged_data <- bind_rows(lapply(raw_records, function(record) record$row))
raw_import_review <- bind_rows(lapply(raw_records, function(record) record$review))
raw_import_review <- filter(
  raw_import_review,
  malformed_lines > 0 | incomplete_quotes > 0 |
    missing_fields > 0 | duplicate_fields > 0
)


#export the file 
write.csv(
  raw_import_review,
  file.path(output_folder, "raw_import_review.csv"),
  row.names = FALSE
)

stopifnot(nrow(merged_data) == length(file_list))


# Data quality validation against SOP 
#combine into one table called merged_data
if (interactive()) View(merged_data) #our dataframe group 12 data

#download the raw file 
write.csv(
  merged_data,
  file.path(output_folder, "merged_data.csv"),
  row.names = FALSE)


dim(merged_data) #28126rows & 21 columns
head(merged_data)  
str(merged_data)  #all 20 variables are chr

sop <- read.csv("IMPC_SOP_2026.csv")

names(sop) 
str(sop)
dim(sop)#10 rows 6 columns

sop$dataField #checking dataField column in SOP = have 10 rows with all the VARIABLES (will need to flip this) but our dataframe has 20 columns as SOP used lacz_* for all lacz

#compare column names between merged_data and SOP
setdiff(selected_columns, sop$dataField) #merged_data names
#13 names do not match exactly. 11 lacZ columns are represented by lacz_* in the SOP: parameter_stable_id, p_value and 11 lacz tissue columns & p_value here but pvalue in the SOP

setdiff(sop$dataField, names(merged_data)) #dataField names
#3 differences: parameter_id, pvalue and lacz_*

#show SOP data types , min and max values
sop[, c("dataField", "dataType", "minValue", "maxValue")]

str(merged_data)
#all columns are character in merged_data but sop; expects pvalue to be float

sum(is.na(merged_data)) #number of na values in merged data- 4361
colSums(is.na(merged_data)) #number of na values in merged data in each column


#compare column lengths against the SOP and counts values outside the specified minimum and maximum= finding the ones OUTSIDE specified min and max
#gene_symbol: 1 to 13 characters = 16 outside of SOP
sum(nchar(merged_data$gene_symbol) > 13 | 
      nchar(merged_data$gene_symbol) < 1, na.rm = TRUE)

#analysis_id: SOP says 15 characters but all IDs have 12
sum(nchar(merged_data$analysis_id) != 15, na.rm = TRUE)

#gene_accession_id: 9 to 11 characters = 1  outside of SOP
sum(nchar(merged_data$gene_accession_id) < 9 |
      nchar(merged_data$gene_accession_id) > 11, na.rm = TRUE)

#strain_name: 3 to 25 characters = 277  outside of SOP
sum(nchar(merged_data$strain_name) < 3 |
      nchar(merged_data$strain_name) > 25, na.rm = TRUE)

#mouse_life_stage: 4 to 17 characters=12  outside of SOP
sum(nchar(merged_data$mouse_life_stage) < 4 |
      nchar(merged_data$mouse_life_stage) > 17, na.rm = TRUE)

#parameter_stable_id: 15 to 20 characters = 0 = everythign is good
sum(nchar(merged_data$parameter_stable_id) < 15 |
      nchar(merged_data$parameter_stable_id) > 20, na.rm = TRUE)

#parameter_name: 2 to 200 characters = 0 = everything is good
sum(nchar(merged_data$parameter_name) < 2 |
      nchar(merged_data$parameter_name) > 200, na.rm = TRUE)

#allele_symbol: 10 to 35 characters = 0 = everythign is good
sum(nchar(merged_data$allele_symbol) < 10 |
      nchar(merged_data$allele_symbol) > 35, na.rm = TRUE)

#check all lacZ column lengths against SOP , column 9-19 & should have 7-19 characters
lacz_columns = merged_data[, 9:19]
lapply(lacz_columns, function(x) {
  sum(nchar(x) < 7 | nchar(x) > 19, na.rm = TRUE)
}) #have a lot of values outside of max and min : lacz_blood 2926, lacz_brain 47, lacz_colon 260 , lacz_eye 3283, lacz_heart 6687, lacz_kidney 243, lacz_liver 287, lacz_lung 265, lacz_skeletal_muscle 6660, lacz_skin 228, lacz_vascular_system 6662

#convert p values from char to numeric, in a temporary variable
p_test = as.numeric(merged_data$p_value)

#check the values
summary(p_test)

#check data type
class(p_test)

#count values outside the SOP range = 1
sum(p_test < 0 | p_test > 1, na.rm = TRUE)

#look at the values that failed to meet the min and max
#check the different lengths of analysis_id = have 28125 12 characters & 1 has 27 characters
table(nchar(merged_data$analysis_id), useNA = "always")
merged_data$analysis_id[nchar(merged_data$analysis_id) == 27] # "an8318685381111111111111111"

#check the gene accession ID that failed = ":1919011"
unique(
  merged_data$gene_accession_id[
    !is.na(merged_data$gene_accession_id) &
      (nchar(merged_data$gene_accession_id) < 9 |
         nchar(merged_data$gene_accession_id) > 11)])

#check gene symbols that failed = have 16 & NA
unique(merged_data$gene_symbol[
  nchar(merged_data$gene_symbol) < 1 |
    nchar(merged_data$gene_symbol) > 13])

#check strain names that failed = 1 name
unique(merged_data$strain_name[
  nchar(merged_data$strain_name) < 3 |
    nchar(merged_data$strain_name) > 25])

#check mouse life stages that failed = 13
unique(merged_data$mouse_life_stage[
  nchar(merged_data$mouse_life_stage) < 4 |
    nchar(merged_data$mouse_life_stage) > 17])

#check the p-value outside the 0-1 range = one being "1.677300689"
merged_data$p_value[
  !is.na(p_test) & (p_test < 0 | p_test > 1)]

#investigate the lacZ values
#show all the lacZ values outside the SOP limits - have A LOT OF ERRORS for each lacz
lapply(lacz_columns, function(x) {
  unique(x[nchar(x) < 7 | nchar(x) > 19])
})


#so far we checked the data against SOPs dataField,dataType,minValue,maxValue = still need to compare to exampleValues,remarks
#read the REMARKS rules for each variable
sop[, c("dataField", "remarks")]

#check the EXAMPLE VALUES and REMARKS in the SOP
if (interactive()) View(sop)

#check analysis IDs - count duplicated analysis IDs, excluding missing IDs = 71 duplicates = some IDs have the same ID
sum(duplicated(merged_data$analysis_id) &
      !is.na(merged_data$analysis_id))

#show the names of repeated analysis IDs
unique(merged_data$analysis_id[
  duplicated(merged_data$analysis_id)])

#check different gene symbols = a lot of errors in gene symbols names
sort(unique(merged_data$gene_symbol))

#check gene accession IDs that do not start with MGI: ":1919011"
unique(merged_data$gene_accession_id[
  !grepl("^MGI:", merged_data$gene_accession_id)
])

#check different mouse strains = 10 Name of mouse strain. Values from SOP are Name of mouse strain. Values are B6Brd;B6Dnk;B6N-Tyr<c-Brd>, C57BL/6Brd-Tyr<c-Brd>, C57BL/6Dnk, C57BL/6JTyr;C57BL/6N, C57BL/6N, C57BL/6NCrl, C57BL/6NJ, C57BL/6NTac, C57BL/6NTacDen
unique(merged_data$strain_name) #we have an extra value of "6NCrl"  

#check different mouse life stages = have 237 NA & a lot of errors in each value
table(merged_data$mouse_life_stage, useNA = "always")

#check parameter IDs- a lot of errors
unique(merged_data$parameter_stable_id)

#check phenotype parameter names - some errors eg. repetition and no capital letter
sort(unique(merged_data$parameter_name))

# Inspect original allele symbols and count missing values.
unique(merged_data$allele_symbol) #many errors in allele_symbol
sum(is.na(merged_data$allele_symbol)) #259

#check different values in all lacZ columns = a LOT of different names - should only have 6 different names though
lapply(lacz_columns, function(x) {
  table(x, useNA = "always")
})


#keep the original dataset unchanged
raw_data = merged_data


#as we have seen there are many errors, missing values, duplicated etc we need to check this
#1. count actual NA values in every column
all_missing_values = colSums(is.na(merged_data))
all_missing_values 

#2. count empty values
empty_values = sapply(merged_data, function(x) {
  sum(!is.na(x) & trimws(as.character(x)) == "")
})
empty_values #none have empty values

#3.match the data column names to the SOP names- checking length - its got 9 for allele_symbol, parameter_name and source_file and parameter_stable_id
length_errors = c()
for (column in names(merged_data)) {
  if (column == "p_value") next
  sop_name <- column
  if (column == "parameter_stable_id") {
    sop_name <- "parameter_id"}
  
  if (grepl("^lacz_", column)) {
    sop_name <- "lacz_*"}
  
  rule <- sop[sop$dataField == sop_name, ]
  
  minimum <- rule$minValue[1]
  maximum <- rule$maxValue[1]
  
  lengths <- nchar(merged_data[[column]])
  
  length_errors[column] <- sum(
    lengths < minimum | lengths > maximum,
    na.rm = TRUE
  )
}
length_errors

#Add p_value separately to length_errors (everything is character but this is numeric)
p_test = suppressWarnings(as.numeric(trimws(merged_data$p_value)))

length_errors["p_value"] <- sum(
  p_test < 0 | p_test > 1,
  na.rm = TRUE
)

length_errors

#4.combine the results into one table
data_quality = data.frame(
  column = names(merged_data),
  missing = as.integer(all_missing_values),
  empty = as.integer(empty_values),
  outside_SOP_limits = as.integer(
    length_errors[names(merged_data)]
  )
)
View(data_quality)

#5.add a column to data_quality table for formatting problems
data_quality$format_to_review = NA_integer_

#6.Count gene symbols containing characters other than letters or numbers
data_quality$format_to_review[
  data_quality$column == "gene_symbol" 
] = sum(
  grepl("[^A-Za-z0-9]", merged_data$gene_symbol),
  na.rm = TRUE
)

# View the updated table
View(data_quality)

#7.Count gene accession IDs that do not follow MGI: followed by numbers
data_quality$format_to_review[
  data_quality$column == "gene_accession_id"
] = sum(
  !is.na(merged_data$gene_accession_id) &
    !grepl("^MGI:[0-9]+$", merged_data$gene_accession_id)
)

#8.Count parameter IDs containing unexpected characters
data_quality$format_to_review[
  data_quality$column == "parameter_stable_id"
] = sum(
  grepl("[^A-Za-z0-9_]", merged_data$parameter_stable_id),
  na.rm = TRUE
)


#9.Expected life stages based on our group's cleaning rules
valid_stages = c(
  "E9.5", "E12.5", "E15.5", "E18.5",
  "Early adult", "Middle aged adult", "Late adult"
)

#10.Count life stages that do not match these categories
data_quality$format_to_review[
  data_quality$column == "mouse_life_stage"
] = sum(
  !is.na(merged_data$mouse_life_stage) &
    !(merged_data$mouse_life_stage %in% valid_stages)
)

#11.Count p-values that cannot be converted to numeric
data_quality$format_to_review[
  data_quality$column == "p_value"
] = sum(
  !is.na(merged_data$p_value) &
    trimws(merged_data$p_value) != "" &
    is.na(p_test)
)


#12.Expected lacZ categories based on our dataset
valid_lacz = c(
  "No data",
  "ambiguous",
  "expression",
  "imageOnly",
  "no expression",
  "tissue not available"
)


#13.Count values that do not match these categories in each lacZ column
for (column in names(lacz_columns)) {
  
  data_quality$format_to_review[
    data_quality$column == column
  ] = sum(
    !is.na(merged_data[[column]]) &
      !(merged_data[[column]] %in% valid_lacz)
  )
}

View(data_quality)

#14.Show the most common values in lacz_blood
sort(
  table(merged_data$lacz_blood),
  decreasing = TRUE
)

#15.Show the lacZ values and how often they appears
lapply(lacz_columns, function(x) {
  sort(table(x), decreasing = TRUE)
})

#16.Count repeated analysis IDs (excluding missing values) #71
sum(
  duplicated(merged_data$analysis_id) &
    !is.na(merged_data$analysis_id)
)

#export the table calculated above
write.csv(data_quality, file.path(output_folder, "output_cleaning.csv"), row.names = FALSE)
if (interactive()) View(data_quality)


#error notes
#1. issue : all 11 tissues contain many spelling, punctuation and capitalisation variations of the same categories
#SOP specifies six categories.We should therefore only have these values: No data, ambiguous, expression, imageOnly, no expression, tissue not available (6 values)
unique(merged_data$lacz_heart) #have 938 different values instead of 6 values
unique(merged_data$lacz_vascular_system) #have 991 different values instead of 6 values
unique(merged_data$lacz_colon) #have 615 different values instead of 6 values
unique(merged_data$lacz_blood) #have 696 different values instead of 6 values (281 missing)
unique(merged_data$lacz_brain) #have 523 different values instead of 6 values (276 missing)
unique(merged_data$lacz_eye) #have 848 different values instead of 6 values
unique(merged_data$lacz_kidney) #have 645 different values instead of 6 values
unique(merged_data$lacz_liver) #have 644 different values instead of 6 values
unique(merged_data$lacz_lung) #have 644 different values instead of 6 values
unique(merged_data$lacz_skeletal_muscle) #have 947 different values instead of 6 values
unique(merged_data$lacz_skin) #have 616 different values instead of 6 values

#2. issue missing values: 4361 missing values across the dataset- every column is merged_data is missing values apart from strain_name and parameter_name and gene_accession_id and analysis_id

#3. issue gene symbol formatting: 1833 entries have punctuation errors (274 missing) - should look like eg. Scart2

#4. issue gene accession ID: one error ":1919011" - should start with MGI:

#5. issue parameter stable ID formatting: 5342 entries have punctuation errors (288 missing) - it should start with IMPC, M-G-P, JAX and UCD.

#6. issue mouse life stages: 3196 entries have errors (237 missing) - should be either E9.5,E12.5,E15.5,E18.5,Early adult,Middle aged adult,Late adult

#7. p-values should be between 0 and 1 - one is "1.677300689" (291 missing)

#8. issue analysis_id: SOP inconsistency - states that minValue and maxValue are 15 characters, but the remarks and example specify 12 characters
#28125 IDs have 12 characters (matching the SOP remarks but not min/max) & one ID contains 27 characters "an8318685381111111111111111" & 71 IDs appear twice

#9. issue strain names: 277 outside SOP (3 to 25 char) but also SOP says the names are: B6Brd;B6Dnk;B6N-Tyr<c-Brd>, C57BL/6Brd-Tyr<c-Brd>, C57BL/6Dnk, C57BL/6JTyr;C57BL/6N, C57BL/6N, C57BL/6NCrl, C57BL/6NJ, C57BL/6NTac, C57BL/6NTacDen
unique(merged_data$strain_name) #the only name that isnt in the SOP is "6NCrl" 

#show strain names that exceed the SOP limit (3 to 25 char) 
table(merged_data$strain_name[ nchar(merged_data$strain_name) > 25 | nchar(merged_data$strain_name) < 3 ]) #B6Brd;B6Dnk;B6N-Tyr<c-Brd> have it 277 times
sum(merged_data$strain_name == "6NCrl") #have 1 "6NCrl" 

# Check allele symbols against gene names and check for missing brackets
#check allele_symbol column
unique(merged_data$allele_symbol) #a lot of errors

# Check allele symbols that are missing the closing >
merged_data$allele_symbol[
  !grepl(">", merged_data$allele_symbol, fixed = TRUE)
] #"Adar<tm1b(EUCOMM)Wtsi"

# Check allele symbols that are missing the opening <
merged_data$allele_symbol[
  !grepl("<", merged_data$allele_symbol, fixed = TRUE)
] # tm3b(KOMP)Wtsi>

#11. issue: Parameter names - have some repeats - need to sort it out
unique(merged_data$parameter_name)

# Count different parameter names = 1116
length(unique(merged_data$parameter_name))

# Count different names ignoring capitalisation = 1069 - some names differ only in capitalisation
length(unique(tolower(merged_data$parameter_name)))



# Data cleaning 
# Correct verified gene and strain values
# Correct the verified gene accession ID, strain name and allele symbol
# ":1919011" - should start with MGI:
gene_id_fix <- !is.na(merged_data$gene_accession_id) &
  merged_data$gene_accession_id == ":1919011"
merged_data$gene_accession_id[gene_id_fix] <- "MGI:1919011"
sum(merged_data$gene_accession_id == ":1919011") #0

# 6NCrl
strain_review <- filter(merged_data, strain_name == "6NCrl")
if (interactive()) View(strain_review)
nrow(strain_review) #1 = have to fix it

# Correct the strain name to the SOP-listed value
merged_data$strain_name[
  merged_data$strain_name == "6NCrl"
] <- "C57BL/6NCrl"

# Check the correction
sum(merged_data$strain_name == "6NCrl") #now have 0
unique(merged_data$strain_name) #no more error



#fix error in allele symbol ; 1 error - tm3b(KOMP)Wtsi>
# Clean allele symbols

#save original values
original_allele <- merged_data$allele_symbol

#fix missing gene name for Itih4
merged_data$allele_symbol[
  merged_data$gene_accession_id == "MGI:109536" &
    merged_data$allele_symbol == "tm3b(KOMP)Wtsi>"
] <- "Itih4<tm3b(KOMP)Wtsi>"

#find allele symbols containing <
x <- merged_data$allele_symbol
has_bracket <- !is.na(x) & grepl("<", x, fixed = TRUE)

#separate gene name and allele information
gene_part <- sub("<.*", "", x[has_bracket])
allele_part <- sub("^[^<]*", "", x[has_bracket])

#remove punctuation from gene names
gene_part <- gsub("[^A-Za-z0-9]", "", gene_part)

#put gene name and allele information back together
merged_data$allele_symbol[has_bracket] <- paste0(gene_part, allele_part)

#remove punctuation and extra brackets from allele information
x <- merged_data$allele_symbol
has_bracket <- !is.na(x) & grepl("<", x, fixed = TRUE)

gene_part <- sub("<.*", "", x[has_bracket])
allele_part <- sub("^[^<]*<", "", x[has_bracket])

allele_clean <- gsub("[^A-Za-z0-9>]", "", allele_part)

#find allele information containing KOMP or EUCOMM
can_fix <- grepl(
  "^tm[A-Za-z0-9]+(KOMP|EUCOMM)[A-Za-z0-9]+>$",
  allele_clean,
  ignore.case = TRUE
)

#put one pair of brackets around KOMP or EUCOMM
allele_clean[can_fix] <- sub(
  "(KOMP|EUCOMM)", "(\\1)",
  allele_clean[can_fix],
  ignore.case = TRUE
)

#compare original and corrected allele symbols
rows <- which(has_bracket)

allele_corrections <- data.frame(
  original = x[has_bracket][can_fix],
  corrected = paste0(gene_part[can_fix], "<", allele_clean[can_fix])
)

View(unique(allele_corrections))

#apply corrections
merged_data$allele_symbol[rows[can_fix]] <-
  allele_corrections$corrected


#fix remaining missing closing bracket
merged_data$allele_symbol[
  merged_data$allele_symbol == "Adar<tm1b(EUCOMM)Wtsi"
] <- "Adar<tm1b(EUCOMM)Wtsi>"


#check remaining allele symbols with bracket errors
x <- merged_data$allele_symbol

allele_bracket_review <- merged_data[
  !is.na(x) &
    (nchar(gsub("[^<]", "", x)) != nchar(gsub("[^>]", "", x)) |
       nchar(gsub("[^(]", "", x)) != nchar(gsub("[^)]", "", x))),
  c("gene_accession_id", "gene_symbol", "allele_symbol", "source_file")
]

nrow(allele_bracket_review) #0
View(unique(allele_bracket_review)) #0


#check allele symbols that dont match gene symbols
allele_name_review <- merged_data[
  !is.na(merged_data$allele_symbol) &
    !is.na(merged_data$gene_symbol) &
    !startsWith(merged_data$allele_symbol,
                paste0(merged_data$gene_symbol, "<")),
  c("gene_accession_id", "gene_symbol", "allele_symbol", "source_file")
]

nrow(allele_name_review) #1819
View(unique(allele_name_review))

#check Sfxn3 mismatch
merged_data[
  merged_data$gene_accession_id == "MGI:2137679",
  c("gene_accession_id", "gene_symbol", "allele_symbol", "source_file")
] #should be Sfxn3<tm1b(KOMP)Wtsi> and not Sfxn7<tm1b(KOMP)Wtsi> = human error

#fix Sfxn7 typo to match Sfxn3
merged_data$allele_symbol[
  merged_data$gene_accession_id == "MGI:2137679" &
    merged_data$allele_symbol == "Sfxn7<tm1b(KOMP)Wtsi>"
] <- "Sfxn3<tm1b(KOMP)Wtsi>"

#check if the error is fixed
sum(merged_data$allele_symbol == "Sfxn7<tm1b(KOMP)Wtsi>", na.rm = TRUE) #0

#fix Sars1 capitalisation in allele symbol - didnt want to match gene symbol later on, so have to adjust this
merged_data$allele_symbol[
  merged_data$gene_accession_id == "MGI:102809"
] <- sub(
  "^SARS1<", "Sars1<",
  merged_data$allele_symbol[
    merged_data$gene_accession_id == "MGI:102809"
  ]
)

#remove remaining unwanted punctuation from allele symbols
merged_data$allele_symbol <- gsub(
  "[^A-Za-z0-9<>()]",
  "",
  merged_data$allele_symbol
)


#restore original allele names containing the valid tm1.1 pattern
period_rows <- !is.na(original_allele) &
  grepl("<tm1\\.1\\(NCOM\\)Mfgc>$", original_allele)

merged_data$allele_symbol[period_rows] <- original_allele[period_rows]

#restore tm1.1 for the remaining three records
needs_fix <- !is.na(original_allele) &
  grepl("tm1\\.1", original_allele) &
  !grepl("tm1\\.1", merged_data$allele_symbol)

merged_data$allele_symbol[needs_fix] <- sub(
  "tm11", "tm1.1",
  merged_data$allele_symbol[needs_fix],
  fixed = TRUE
)

#check how many records were corrected
sum(needs_fix)


#check the corrected values
unique(merged_data$allele_symbol[period_rows]) #"Ube2j1<tm1.1(NCOM)Mfgc>" "Trpc6<tm1.1(NCOM)Mfgc>" 


#compare original and cleaned allele symbols containing periods

allele_period_review <- data.frame(
  original = original_allele,
  cleaned = merged_data$allele_symbol
)

#keep only rows where the original contains a period
allele_period_review <- allele_period_review[
  !is.na(allele_period_review$original) &
    grepl("\\.", allele_period_review$original),
]

#remove repeated examples
allele_period_review <- unique(allele_period_review)

# See how many different allele symbols contain periods
nrow(allele_period_review)

# View the original and cleaned versions side by side
View(allele_period_review) #2849 were cleaned


# Check for unwanted characters, allowing periods in allele symbols
sum(grepl("[^A-Za-z0-9<>().]",
          merged_data$allele_symbol), na.rm = TRUE) #0

merged_data$gene_symbol <- gsub("[^A-Za-z0-9]", "", merged_data$gene_symbol)
# The group bespoke file lists Sars1 for MGI:102809.
# Apply this verified case correction for that ID. Preserve case for other genes.
sars1_fix <- merged_data$gene_accession_id %in% "MGI:102809" &
  tolower(merged_data$gene_symbol) %in% "sars1"
merged_data$gene_symbol[sars1_fix] <- "Sars1"



# Standardise life-stage labels, for example e095 and e95 to E9.5.
merged_data$mouse_life_stage <- tolower(
  gsub("[^A-Za-z0-9]", "", merged_data$mouse_life_stage))

merged_data$mouse_life_stage [merged_data$mouse_life_stage  %in% c("e095", "e95")] <- "E9.5"
merged_data$mouse_life_stage [merged_data$mouse_life_stage  == "e125"] <- "E12.5"
merged_data$mouse_life_stage [merged_data$mouse_life_stage  == "e155"] <- "E15.5"
merged_data$mouse_life_stage [merged_data$mouse_life_stage  == "e185"] <- "E18.5"
merged_data$mouse_life_stage[merged_data$mouse_life_stage == "middleagedadult"] <- "Middle aged adult"
merged_data$mouse_life_stage[merged_data$mouse_life_stage == "earlyadult"] <- "Early adult"
merged_data$mouse_life_stage[merged_data$mouse_life_stage == "lateadult"] <- "Late adult"
table(merged_data$mouse_life_stage, useNA = "always")


# Read p-values as numbers, including scientific notation.
# Keep anomalous observations for review. One source p value is outside [0,1].
p_value_original <- merged_data$p_value
p_value_text <- trimws(p_value_original)
p_value_text[p_value_text %in% c("", "NA")] <- NA
merged_data$p_value <- suppressWarnings(as.numeric(p_value_text))
invalid_p <- !is.na(p_value_text) &
  (is.na(merged_data$p_value) | merged_data$p_value < 0 | merged_data$p_value > 1)
p_value_review <- data.frame(
  analysis_id = merged_data$analysis_id[invalid_p],
  p_value_original = p_value_original[invalid_p]
)
merged_data$p_value[invalid_p] <- NA

if (interactive()) View(merged_data$p_value)



# Check parameter IDs against the course reference
parameter_reference <- read.csv(parameter_file, stringsAsFactors = FALSE)

# Get valid IDs from the reference
parameter_reference$parameterId <- trimws(parameter_reference$parameterId)
reference_ids <- parameter_reference$parameterId

#save original IDs
original_parameter_id <- merged_data$parameter_stable_id
merged_data$source_parameter_id <- original_parameter_id

#remove unexpected punctuation and standardise uppercase
parameter_candidate <- toupper(
  gsub("[^A-Za-z0-9_]", "", original_parameter_id) #make it upper case and remove any characters apaart from _
)

# Remove unwanted characters from parameter IDs
merged_data$parameter_stable_id <- gsub(
  "[^A-Za-z0-9_]", "",
  merged_data$parameter_stable_id
)

# Check that unwanted characters have been removed
sum(grepl("[^A-Za-z0-9_]", merged_data$parameter_stable_id), na.rm = TRUE) # 0


#standardise names for comparison
reference_names <- tolower(
  gsub("[^A-Za-z0-9]", "", parameter_reference$name)
)

data_names <- tolower(
  gsub("[^A-Za-z0-9]", "", merged_data$parameter_name)
)

# Match BOTH the corrected ID and the parameter name
reference_pairs <- paste(reference_ids, reference_names)

candidate_pairs <- paste(parameter_candidate, data_names)

# Apply a candidate only when the reference ID is unique and the name matches.
unique_reference_ids <- reference_ids[
  !duplicated(reference_ids) & !duplicated(reference_ids, fromLast = TRUE)
]

can_fix_id <- !is.na(original_parameter_id) &
  !is.na(merged_data$parameter_name) &
  !(original_parameter_id %in% reference_ids) &
  parameter_candidate %in% unique_reference_ids &
  candidate_pairs %in% reference_pairs

#apply corrections based on the reference
merged_data$parameter_stable_id[can_fix_id] <- parameter_candidate[can_fix_id]

#find IDs that match a reference ID after converting to uppercase
uppercase_id <- toupper(merged_data$parameter_stable_id)

#only update IDs whose uppercase version are in the reference so that the two match
case_fix <- !is.na(merged_data$parameter_stable_id) &
  !is.na(merged_data$parameter_name) &
  paste(uppercase_id, data_names) %in% reference_pairs

merged_data$parameter_stable_id[case_fix] <- uppercase_id[case_fix]

#identify IDs still unmatched
unmatched_id <- !(merged_data$parameter_stable_id %in% reference_ids)



#cleaning analysis ID
#71 repeated analysis_id occurrences
sum(duplicated(merged_data$analysis_id) &
      !is.na(merged_data$analysis_id))

analysis_id_frequency <- as.data.frame(
  table(merged_data$analysis_id)
)

colnames(analysis_id_frequency) <- c(
  "analysis_id",
  "frequency"
)
analysis_id_frequency <- analysis_id_frequency[
  analysis_id_frequency$frequency > 1, 
]

if (interactive()) View(analysis_id_frequency)

 
# Count identical rows before LacZ standardisation
sum(duplicated(merged_data[, selected_columns])) #34
# Keep all source rows for the separately reviewed duplicate decisions


# Keep No data and tissue not available as separate LacZ text values.
# Existing missing values remain NA.
cols <- selected_columns[9:19]

# Clean lacZ values according to the six SOP categories
merged_data[cols] <- lapply(merged_data[cols], function(x) {
  
  cleaned <- tolower(gsub("[^A-Za-z]", "", x))
  
  x[!is.na(cleaned) & cleaned == "nodata"] <- "No data"
  x[!is.na(cleaned) & cleaned == "ambiguous"] <- "ambiguous"
  x[!is.na(cleaned) & cleaned == "expression"] <- "expression"
  x[!is.na(cleaned) & cleaned == "imageonly"] <- "imageOnly"
  x[!is.na(cleaned) & cleaned == "noexpression"] <- "no expression"
  x[!is.na(cleaned) & cleaned == "tissuenotavailable"] <- "tissue not available"
  
  x
})

# Check the results - fixed the lacZ values = only SOP values now
for (col in cols) {
  cat("\n", col, "\n")
  print(sort(table(merged_data[[col]], useNA = "ifany")))
}


# View final allele symbols
if (interactive()) View(merged_data)
#all data have 6 SOP values

#change analysis_ID which is an8318685381111111111111111

merged_data$analysis_id[
  merged_data$analysis_id == "an8318685381111111111111111"
] <- "an8318685381"

# Check IDs exceeding 12 characters
sum(nchar(merged_data$analysis_id) > 12, na.rm = TRUE) # 0


# Remove identical rows
# A repeated analysis ID can identify rows with different data.
# Create a copy of our cleaned data
clean_merged <- merged_data
dim(clean_merged)  #28126 rows

# Count duplicated rows
sum(duplicated(clean_merged[, selected_columns])) #have 60 EXACTLY duplicates rows

# Save duplicates before removing them
removed_duplicates <- clean_merged[
  duplicated(clean_merged[, selected_columns]), ]

# Remove duplicated rows
clean_merged <- clean_merged[
  !duplicated(clean_merged[, selected_columns]), ]

# Check that duplicates are removed
sum(duplicated(clean_merged[, selected_columns])) # 0 duplicated rows

# Check remaining rows and columns
dim(clean_merged) #28066 rows

# Find rows with repeated analysis IDs
analysis_id_review <- clean_merged[
  duplicated(clean_merged$analysis_id) |
    duplicated(clean_merged$analysis_id, fromLast = TRUE), ]

# Count how many different analysis IDs are repeated
length(unique(analysis_id_review$analysis_id)) # 11 IDs duplicated = 22 rows in total

# View the analysis IDs
View(analysis_id_review)                      

#remove the eleven reviewed _1.csv rows after removing identical rows= they are EXACTLY THE SAME as their copies, we just have 2 copies of the same source file eg."an2384968383.csv" and "an2384968383_1.csv" & the _1 files have some NA values
drop_sources <- c(
  "an2384968383_1.csv", "an2545885430_1.csv", "an5613392474_1.csv",
  "an5683732427_1.csv", "an6172457996_1.csv", "an6915814891_1.csv",
  "an8973666443_1.csv" , "an1904828719_1.csv" ,	"an3097747560_1.csv",
  "an4233594533_1.csv" , "an7556830679_1.csv" 
)
clean_merged <- clean_merged[!(clean_merged$source_file %in% drop_sources), ]
View(clean_merged) #28055 = removed 11 rows

# Find rows with repeated analysis IDs
analysis_id_review <- clean_merged[
  duplicated(clean_merged$analysis_id) |
    duplicated(clean_merged$analysis_id, fromLast = TRUE), ]

sum(duplicated(clean_merged$analysis_id)) #0

#repeat the same validation against SOP steps to validate the cleaned version 
lacz_columns <- clean_merged[, 9:19]
lacz_columns

sum(is.na(clean_merged)) #number of na values in merged data- 4642
colSums(is.na(clean_merged)) #number of na values in merged data in each column


#gene_symbol: 1 to 13 characters = 0
sum(nchar(clean_merged$gene_symbol) > 13 | nchar(clean_merged$gene_symbol) < 1, na.rm = TRUE)

# The SOP length columns say 15; the description and example say 12 
sum(nchar(clean_merged$analysis_id) !=12, na.rm = TRUE)#0 so all analysis_id has 12 characters

#gene_accession_id: 9 to 11 characters = 0
sum(nchar(clean_merged$gene_accession_id) < 9 |
      nchar(clean_merged$gene_accession_id) > 11, na.rm = TRUE)

#strain_name: 3 to 25 characters = 276
sum(nchar(clean_merged$strain_name) < 3 |
      nchar(clean_merged$strain_name) > 25, na.rm = TRUE)

#check which strain names are outside the SOP length limits
unique(clean_merged$strain_name[
  nchar(clean_merged$strain_name) > 25 |
    nchar(clean_merged$strain_name) < 3
]) #had 277 but fixed "6NCrl" & alsso, all 276 values are for "B6Brd;B6Dnk;B6N-Tyr<c-Brd>"
#this is okay as even though the SOP says between 3 and 25, it gives "B6Brd;B6Dnk;B6N-Tyr<c-Brd>" as one of the values , so we can ignore this

#mouse_life_stage: 4 to 17 characters= 0
sum(nchar(clean_merged$mouse_life_stage) < 4 |
      nchar(clean_merged$mouse_life_stage) > 17, na.rm = TRUE)

#parameter_stable_id: 15 to 20 characters = 0
sum(nchar(clean_merged$parameter_stable_id) < 15 |
      nchar(clean_merged$parameter_stable_id) > 20, na.rm = TRUE)

#parameter_name: 2 to 200 characters = 0
sum(nchar(clean_merged$parameter_name) < 2 |
      nchar(clean_merged$parameter_name) > 200, na.rm = TRUE)

#allele_symbol: 10 to 35 characters = 0
sum(nchar(clean_merged$allele_symbol) < 10 |
      nchar(clean_merged$allele_symbol) > 35, na.rm = TRUE)

#check all lacZ column lengths against SOP , column 9-19 & should have 7-19 characters
lacz_columns = clean_merged[, 9:19]

#show lacZ values outside SOP length limits
lacz_outside_SOP <- lapply(lacz_columns, function(x) {
  unique(x[nchar(x) < 7 | nchar(x) > 19])
})

lacz_outside_SOP #only values are NA and "tissue not available" because it is 21 char = so outisde of SOP ,so its fine

#check unique values in each lacZ column
lapply(lacz_columns, unique) #have all 6 values = no other values with errors

#check p-value
class(clean_merged$p_value) # numeric

#check the summary of p-values - nothing above 1
summary(clean_merged$p_value)

#count p-values outside the SOP (0 to 1)
sum(clean_merged$p_value < 0 |
      clean_merged$p_value > 1, na.rm = TRUE) # 0

#count missing p-values
sum(is.na(clean_merged$p_value)) #292 ; decided to keep all NA values in the dataframe ,  thats why we havent removed

#had different lengths for analysis_id = had 28124 12 characters & 1 27 characters- fixed that
#check the lengths of analysis IDs
table(nchar(clean_merged$analysis_id), useNA = "always") #now has 28055 rows as removed duplicates - all with 12 characters 

#previously had gene accession ID that failed = ":1919011"
unique(merged_data$gene_accession_id[
  nchar(merged_data$gene_accession_id) < 9 |
    nchar(merged_data$gene_accession_id) > 11])
#after cleaning have 0 

#check gene accession IDs without the correct MGI format
sum(!grepl("^MGI:[0-9]+$", clean_merged$gene_accession_id), na.rm = TRUE) # 0 = all start with MGI

#check gene symbols that were outside SOP= had 16 & NA
sum(nchar(clean_merged$gene_symbol) < 1 |
      nchar(clean_merged$gene_symbol) > 13, na.rm = TRUE) 
#after cleaning have 0 

#check strain names that failed = had 1 name
unique(merged_data$strain_name[
  nchar(merged_data$strain_name) < 3 |
    nchar(merged_data$strain_name) > 25])
#have only "B6Brd;B6Dnk;B6N-Tyr<c-Brd>" which is ok - its in the SOP

#check mouse life stages
valid_stages <- c(
  "E9.5", "E12.5", "E15.5", "E18.5",
  "Early adult", "Middle aged adult", "Late adult"
)

#show the unique life stages
unique(clean_merged$mouse_life_stage)
 #they all correct sop stagaes & have NA as well 

#how many outside the SOP
sum(!is.na(clean_merged$mouse_life_stage) &
      !(clean_merged$mouse_life_stage %in% valid_stages)) #have 0 now

#so far we checked the data against SOPs dataField,dataType,minValue,maxValue

#check analysis IDs - count duplicated analysis IDs, excluding NA
sum(duplicated(clean_merged$analysis_id) &
      !is.na(clean_merged$analysis_id))

#find gene symbols containing special characters = have 0
unique(clean_merged$gene_symbol[
  grepl("[^A-Za-z0-9]", clean_merged$gene_symbol)])

#check gene accession IDs that do not start with MGI: = have 0
unique(clean_merged$gene_accession_id[
  !grepl("^MGI:", clean_merged$gene_accession_id)
])

#check different mouse strains = have 9 now, had 10 before with 1 error = so its good
unique(clean_merged$strain_name)

#check different mouse life stages = have 237 NA and 7 categories - exactly like in SOP, no other errors
table(clean_merged$mouse_life_stage, useNA = "always")



#check parameter IDs against the reference file
sum(!is.na(clean_merged$parameter_stable_id) &
      !(clean_merged$parameter_stable_id %in% reference_ids)) #5988 dont match the reference file

#find unmatched parameter IDs
unmatched_ids <- unique(clean_merged$parameter_stable_id[
  !is.na(clean_merged$parameter_stable_id) &
    !(clean_merged$parameter_stable_id %in% reference_ids)
])

#count unique unmatched IDs 
length(unmatched_ids) #1335

#check if uppercase IDs match the reference 
sum(toupper(unmatched_ids) %in% toupper(reference_ids)) #0


#view unmatched IDs and their parameter names
parameter_review <- clean_merged[
  !is.na(clean_merged$parameter_stable_id) &
    !(clean_merged$parameter_stable_id %in% reference_ids),
  c("parameter_stable_id", "parameter_name")
]

nrow(parameter_review) #5988
if (interactive()) View(unique(parameter_review))

#compare IDs without underscores
sum(
  gsub("_", "", unmatched_ids) %in%
    gsub("_", "", reference_ids)
) #231

#find IDs that still have no match
remaining_ids <- unmatched_ids[
  !(gsub("_", "", unmatched_ids) %in%
      gsub("_", "", reference_ids))
]

length(remaining_ids) #1104

#view their IDs and parameter names
remaining_review <- parameter_review[
  parameter_review$parameter_stable_id %in% remaining_ids,
]

if (interactive()) View(unique(remaining_review))

#standardise remaining parameter names
remaining_names <- tolower(
  gsub("[^A-Za-z0-9]", "", remaining_review$parameter_name)
)

ref_names <- tolower(
  gsub("[^A-Za-z0-9]", "", parameter_reference$name)
)

#count records whose names match the reference
sum(remaining_names %in% ref_names) #2518

#remaining records with names found in the reference
remaining_name_matches <- remaining_review[
  remaining_names %in% ref_names,
]

#remaining records with names absent from the reference
remaining_no_name_match <- remaining_review[
  !(remaining_names %in% ref_names),
]

#find unique IDs in each group
length(unique(remaining_name_matches$parameter_stable_id)) #545
length(unique(remaining_no_name_match$parameter_stable_id)) #559

#545 IDs don't match but their parameter names do, 559 IDs and their parameter names don't match the reference
#need to compare with the SQL audit


#parameter names = 5988 records
#check phenotype parameter names
length(unique(clean_merged$parameter_name)) #1116 different parameter names

#check unique names ignoring capitalisation
length(unique(tolower(clean_merged$parameter_name))) #1069

#check if the same parameter ID has different names
parameter_name_check <- clean_merged %>%
  filter(!is.na(parameter_stable_id)) %>%
  group_by(parameter_stable_id) %>%
  filter(n_distinct(parameter_name, na.rm = TRUE) > 1) %>%
  ungroup()

nrow(parameter_name_check) #0

#check for parameter names that match the reference file
reference_pairs <- paste(
  reference_ids,
  tolower(gsub("[^A-Za-z0-9]", "", parameter_reference$name))
)

data_pairs <- paste(
  clean_merged$parameter_stable_id,
  tolower(gsub("[^A-Za-z0-9]", "", clean_merged$parameter_name))
)

#check how many names dont match
name_errors <- clean_merged[
  !is.na(clean_merged$parameter_stable_id) &
    clean_merged$parameter_stable_id %in% reference_ids &
    !(data_pairs %in% reference_pairs),
  c("parameter_stable_id", "parameter_name")
]

nrow(name_errors) #0




#check allele symbol names 3312
length(unique(clean_merged$allele_symbol))

#check for missing allele symbols
sum(is.na(clean_merged$allele_symbol)) #259

#unique/ all allele symbols
if (interactive()) View(unique(clean_merged["allele_symbol"]))

# Flag allele symbols with characters excluding .
sum(grepl("[^A-Za-z0-9<>()_-]", clean_merged$allele_symbol),
    na.rm = TRUE) #7460 = have .

#check allele symbols with missing brackets
x <- clean_merged$allele_symbol

allele_bracket_check <- clean_merged[
  !is.na(x) &
    (nchar(gsub("[^<]", "", x)) != nchar(gsub("[^>]", "", x)) |
       nchar(gsub("[^(]", "", x)) != nchar(gsub("[^)]", "", x))),
  c("gene_accession_id", "gene_symbol", "allele_symbol", "source_file")
]
nrow(allele_bracket_check)
if (interactive()) View(unique(allele_bracket_check)) #0

#check if allele symbols match gene symbols
allele_name_check <- clean_merged[
  !is.na(clean_merged$allele_symbol) &
    !is.na(clean_merged$gene_symbol) &
    !startsWith(clean_merged$allele_symbol,
                paste0(clean_merged$gene_symbol, "<")),
  c("gene_accession_id", "gene_symbol", "allele_symbol")
]

nrow(allele_name_check) #0



#count missing values in final cleaned data
all_missing_values <- colSums(is.na(clean_merged))
all_missing_values #columns still have NA values but we decided to keep them

#count empty values in final cleaned data
empty_values <- sapply(clean_merged, function(x) {
  sum(!is.na(x) & trimws(as.character(x)) == "")
})
empty_values #none


#export cleaned data with the source filename and original parameter ID
cat("Missing allele symbols in final export:", sum(is.na(clean_merged$allele_symbol)), "\n")
cat("Missing p-values in final export:", sum(is.na(clean_merged$p_value)), "\n")
write.csv(
  clean_merged[, c(selected_columns, "source_file", "source_parameter_id")],
  file.path(output_folder, "merged_clean_final_version.csv"),
  row.names = FALSE
)

dim(clean_merged) #28055 , 22
View(clean_merged)