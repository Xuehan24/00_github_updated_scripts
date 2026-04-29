############################################################
## Immune cell marker definitions with annotations
## Each block includes:
## - Cell type name
## - Biological interpretation
############################################################


############################################################
## 1. BASIC LINEAGE MARKERS (COARSE CELL TYPES)
############################################################

basic.marker <- list(

  monocytes = c(
    # Monocytes (classical + non-classical)
    # Innate myeloid cells, phagocytosis, inflammation
    "LYZ", "CD14", "CSF3R", "S100A8", "S100A9",
    "FCGR3A", "CDKN1C", "CX3CR1"
  ),

  DC = c(
    # Dendritic cells (mixed pDC / cDC signals)
    # Antigen presentation, immune activation
    "CD74", "HLA-DPA1", "HLA-DPB1", "CLEC9A",
    "THBD", "CLEC10A", "CD1C", "AXL",
    "SIGLEC6", "IL3RA", "MZB1"
  ),

  T = c(
    # T lymphocytes (CD4, CD8, regulatory, unconventional)
    "CD3D", "CD3E", "CD3G",
    "CD4", "CD8A", "CD8B",
    "FOXP3", "TRGV9", "TRAV1-2"
  ),

  NK = c(
    # Natural Killer cells
    # Innate cytotoxic lymphocytes
    "NKG7", "GNLY", "FGFBP2", "SPON2",
    "FCER1G", "NCAM1", "KLRC1", "XCL2"
  ),

  B = c(
    # B lymphocytes
    # Antibody-producing adaptive immune cells
    "MS4A1", "CD27", "IGHD",
    "IGHM", "TCL1A", "FCRL5"
  ),

  plasma = c(
    # Plasma cells
    # Terminally differentiated antibody-secreting cells
    "JCHAIN", "TNFRSF17", "ITM2C"
  ),

  platelet = c(
    # Platelets / platelet contamination
    # Often ambient RNA or doublets
    "ITGA2B", "PF4", "TUBB1",
    "PPBP", "GP1BB", "NRGN"
  )
)


############################################################
## 2. MYELOID LINEAGE (DCs + MONOCYTES)
############################################################

marker_genes_pDC_M <- list(

  myeloid_core = c(
    # Core myeloid lineage markers
    "CD68", "LYZ"
  ),

  pDC = c(
    # Plasmacytoid dendritic cells
    # Type I interferon producers
    "ITM2C", "LILRA4", "MZB1"
  ),

  ASDC = c(
    # AXL+ SIGLEC6+ DC (ASDC)
    # Transitional pDC–cDC population
    "AXL", "SIGLEC6", "CD22"
  ),

  cDC1 = c(
    # Conventional DC type 1
    # Cross-presentation, CD8 T cell priming
    "CLEC9A", "THBD", "BATF3"
  ),

  cDC2 = c(
    # Conventional DC type 2
    # CD4 T cell priming, inflammatory DCs
    "CLEC10A", "FCER1A", "CD1C"
  ),

  CD14_mono = c(
    # Classical monocytes
    # Inflammatory, S100A8/A9 high
    "CD14", "CSF3R", "S100A8"
  ),

  CD16_mono = c(
    # Non-classical / patrolling monocytes
    "FCGR3A", "CDKN1C", "CX3CR1"
  ),

  confounders = c(
    # Contamination / activation signals
    "C1QA", "PPBP", "GP1BB",
    "IFI6", "IFI44L", "MX1", "IFIT3"
  )
)


############################################################
## 3. B CELLS & PLASMA CELLS
############################################################

markers.basic.B <- c(
  # General B cell identity
  "MS4A1", "CD27", "TNFRSF13B",
  "IGHD", "IGHM", "TCL1A",
  "FGR", "FCRL5", "ITGAX"
)


markers.naive <- c(
  # Naive B cells
  # Immature / antigen-inexperienced
  "MS4A1", "TCL1A", "IGHD",
  "CD38", "PLD4", "VPREB3",
  "FCER2", "SELL"
)


markers.memory <- c(
  # Memory B cells
  # Antigen-experienced
  "MS4A1", "CD27", "IGHM",
  "TNFRSF13B", "COBLL1",
  "TAGLN2", "ITGB1"
)


markers.atypical <- c(
  # Atypical / age-associated / exhausted-like B cells
  "FCRL5", "FCRL3", "ITGAX",
  "FGR", "HCK", "RHOB"
)


markers.plasma <- c(
  # Plasma cells
  # Antibody secretion, ER stress
  "MZB1", "JCHAIN", "TNFRSF17",
  "DERL3", "POU2AF1",
  "IGHA1", "TXNDC11"
)


############################################################
## 4. T / NK / ILC HIERARCHY
############################################################

marker_genes_T_NK <- list(

  T_core = c(
    # All T cells
    "CD3D", "CD3E", "CD3G", "CD4", "CD8A", "CD8B"
  ),

  Tregs = c(
    # Regulatory T cells
    # Immune suppression, tolerance
    "FOXP3", "IL2RA", "CTLA4"
  ),

  CD4 = c(
    # CD4 helper T cells (naive/central memory)
    "CCR7", "SELL", "IL7R", "LEF1", "TCF7"
  ),

  CD8 = c(
    # Cytotoxic CD8 T cells
    "GZMK", "GZMB", "PRF1", "CX3CR1"
  ),

  gdT = c(
    # Gamma-delta T cells
    "TRDC", "TRGV9", "TRDV2"
  ),

  MAIT = c(
    # MAIT cells (innate-like T cells)
    "TRAV1-2", "NCR3", "SLC4A10"
  ),

  ILC = c(
    # Innate lymphoid cells
    # T-like but no TCR
    "SOX4", "KIT", "TNFRSF18"
  ),

  NK = c(
    # Natural Killer cells
    "NKG7", "GNLY", "FGFBP2", "KLRD1"
  ),

  cycling_IFN_platelet = c(
    # Cell cycle, interferon, platelet contamination
    "MKI67", "STMN1", "RRM2",
    "IFI6", "IFI44L",
    "PPBP", "GP1BB"
  )
)
