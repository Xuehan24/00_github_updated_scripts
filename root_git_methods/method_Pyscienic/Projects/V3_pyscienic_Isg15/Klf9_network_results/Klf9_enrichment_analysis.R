
# DIRECTORY ---------------------------------------------------------------

# Set directory ====
setwd("~")
current_directory <- getwd()
print(current_directory)
setwd("Pyscienic/Projects/V3_pyscienic_Isg15/Klf9_network_results/")
current_directory <- getwd()
print(current_directory)



gene_list_Klf_target_genes <- c(
  "Mt1","Mkrn1","Vapa","Serinc3","Thra","Cenpu","Cd47","St3gal5","Mfsd1","Gak",
  "Ypel5","Sos1","Rbbp6","Gtpbp1","Lrrc8a","Ccnd3","Ube2j2","Tbc1d15","Pf4","Lrp6",
  "Mertk","Dnajc3","Uba52","Ubb","Tns1","Gns","Fkbp1b","Zfp560","Zbtb16","Cnppd1",
  "Erp44","Pcif1","Smpdl3a","Tcn2","Klf3","Mtdh","Rnf44","Lamp1","Zfp706","Dek",
  "Rab7","Ell2","Zfpl1","Atg3","H13","Klf9","Rbbp4","Copa","Inpp5a","Pon2","U2af1",
  "Zfp655","Hyou1","Zfp53","Pacs2","Mapk14","Adap1","Stxbp2","Max","Camta1",
  "Fbxl20","Gcc2","Ndufa5","Rab2a","Ier3"
)


length(gene_list_Klf_target_genes)

OUTDIR <- "Regulon_Enrichment"
dir.create(OUTDIR, showWarnings = FALSE)


run_enrichment(
  gene_list   = gene_list_Klf_target_genes,
  cluster_id  = "Klf9_targets",
  outdir      = file.path(OUTDIR, "Klf9_GO_KEGG"),
  analysis_type = "BOTH",  # ← BOTH
  organism    = "mmu"
)






