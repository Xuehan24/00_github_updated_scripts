# How to calculate DFS =====
# DFS before and after

# BEFORE =====
# Original approach might have had:
DFS_event = ifelse(person_neoplasm_status == "With Tumor", 1, 0)
DFS_time = days_to_last_followup  # Simple approach


# After (More Accurate)======
DFS_event = case_when(
  grepl("(recur|progress|tumor.*present|with.*tumor)", tolower(neoplasm_status)) ~ 1,
  tolower(residual_disease) %in% c("yes", "residual", "residual tumor") ~ 1,
  tolower(vital_status) == "dead" ~ 1,  # ← CRITICAL CHANGE
  TRUE ~ 0
),
DFS_time = case_when(
  !is.na(days_to_death) & tolower(vital_status) == "dead" ~ days_to_death,
  !is.na(days_to_last_followup) ~ days_to_last_followup,
  TRUE ~ NA_real_
)


# Difference=====
# Why This Made DFS Significant:
#   Included Deaths as Events: Now deaths count as DFS events (standard definition)
# 
# Better Time Calculation: 
#   Uses actual death time when patient died, not just last follow-up
# 
# More Comprehensive Event Detection: 
    # Added residual disease and better string matching
