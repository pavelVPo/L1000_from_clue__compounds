library(tidyverse)
library(cmapR)

## Input, SEE: https://www.bioconductor.org/packages/release/bioc/vignettes/cmapR/inst/doc/tutorial.html
gtcx_file <- ".../clue/level5_beta_trt_cp_compounds.gctx"
instinfo_file <- ".../clue/instinfo_beta.txt"
compoundinfo_file <- ".../clue/compoundinfo_beta.txt"
cellinfo_file <- ".../clue/cellinfo_beta.txt"
geneinfo_file <- ".../clue/geneinfo_beta.txt"
siginfo_file <- ".../clue/siginfo_beta.txt"

## Output file
output_file <- ".../clue/MMP2_zscores_compounds.csv"

#Reading the whole thing, which is impossible most of the time 
#raw_data <- parse_gctx(input_file)
#Reading columns' meta data to be able to select the interesting subset
column_meta <- read_gctx_meta(input_file, dim="col")
#Reading rows' meta data to be able to select the interesting subset
row_meta <- read_gctx_meta(input_file, dim="row")
#Reading inst_info
inst_descr <- read_tsv(instinfo_file)
#Reading compound_info
compound_descr <- read_tsv(compoundinfo_file)
#Reading cell_info
cell_descr <- read_tsv(cellinfo_file)
gene_descr <- read_tsv(geneinfo_file)
sign_descr <- read_tsv(siginfo_file)

#Make some shorter lists
compound_names <- compound_descr |> select(cmap_name) |>
									distinct() |>
									arrange(cmap_name) # -> vismodegib exists, OK
cervix_cells <- cell_descr |> filter(primary_disease == "cervical cancer") # -> only HELA exists, OK
mmp_genes <- gene_descr |> filter(str_starts(gene_symbol, "MMP") & feature_space == "landmark") # -> MMP1 and MMP2 exist

## So, it will be reasonable to start with the insts for HELA
#Some basic filtering
hela_insts_raw <- inst_descr |> filter(cell_mfc_name == "HELA") |>
								filter(qc_pass == 1) |>
								filter(pert_itime == "24 h") |>
								filter(pert_dose_unit == "uM") |>
								filter(pert_dose > .8 & pert_dose < 1.2) # -> the problem is that there are several insts for the single HELA-compound pair. Which one to use?
#Whate are the differences
hela_insts_raw_summary <- hela_insts |> group_by(pert_mfc_id) |>
							summarise(bead_bathces = str_c(bead_batch, collapse = ", "),
										max_dose = max(pert_dose),
										mean_dose = mean(pert_dose),
										min_dose = min(pert_dose),
										max_count_cv = max(count_cv),
										mean_count_cv = mean(count_cv),
										min_count_cv = min(count_cv),
										max_qc_f_logp = max(qc_f_logp),
										mean_qc_f_logp = mean(qc_f_logp),
										min_qc_f_logp = min(qc_f_logp),
										max_qc_iqr = max(qc_iqr),
										mean_qc_iqr = mean(qc_iqr),
										min_qc_iqr = min(qc_iqr),
										max_qc_slope = max(qc_slope),
										mean_qc_slope = mean(qc_slope),
										min_qc_slope = min(qc_slope),
										max_dyn_range = max(dyn_range),
										mean_dyn_range = mean(dyn_range),
										min_dyn_range = min(dyn_range),
										max_inv_level_10 = max(inv_level_10),
										mean_inv_level_10 = mean(inv_level_10),
										min_inv_level_10 = min(inv_level_10)) # -> So, it is hard to tell right away which record is the best and it is not right away clear whether we can safely average z-scores for the multiple measurements
																			  # -> lets take the record with the qc_slope ~45
#And additional filtering after grouping by cell and compound IDs, lets take the record with the qc_slope ~45
hela_insts <- hela_insts_raw |> group_by(pert_mfc_id) |>
								mutate(dev_qc_slope = abs(45 - qc_slope)) |>
								slice_min(dev_qc_slope, n = 1) |>
								slice_head(n = 1) |>
								ungroup()
#Check uniqueness
n_compounds <- hela_insts |> pull(pert_mfc_id)
n_compounds_unique <- hela_insts |> pull(pert_mfc_id) |> unique() # -> OK

## Prepare the query to extract selected records for HELA
pert_mfc_ids <- hela_insts |> select(pert_mfc_id)
sample_ids <- hela_insts |> select(sample_id) # -> here is the problematic point: sample IDs do not match column names in the original file
inst_ids <- sample_ids |> mutate(inst_id = str_replace(sample_id, "_.._...:", ":")) # -> here is the solution
#Prepare the columns
columns <- column_meta |> left_join(inst_ids, by = c("id" = "inst_id")) |>
							mutate(column = row_number()) |>
							filter(!is.na(sample_id)) |>
							arrange(column)
#Prepare the row, total number of rows corresponds to the total number of genes, thus it is possible to deduce that rows correspond to genes
#Internal ID of MMP-2 is 4313 
rows <- row_meta |> mutate(row = row_number()) |>
						filter(id == "4313")

## Query the big file
hela_data <- parse_gctx(gtcx_file, cid=columns |> pull(column), rid = rows |> pull(row))

## Extract the Z-scores and add the compound data
hela_z <- hela_data@mat |> t() |>
							as.data.frame() |>
							rownames_to_column(var = "record_id") |>
							rename(mmp2 = `4313`) |>
							inner_join(columns, by = c("record_id" = "id")) |>
							select(record_id, sample_id, mmp2) |>
							inner_join(inst_descr) |>
							inner_join(compound_descr, by = c("pert_mfc_id" = "pert_id")) |>
							select(pert_mfc_id, canonical_smiles, mmp2, cmap_name.x, record_id, sample_id) |>
							distinct()

## Output structures along with the Z-scores
write_delim(hela_z, output_file, delim = ";")