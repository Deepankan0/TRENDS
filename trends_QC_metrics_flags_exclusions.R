library(stringr)
library(dplyr)

# =========================================================
# Locate AFNI QC review files
# =========================================================

files <- Sys.glob(
"/mnt/HPStorage/Anc/20250719_afni/derivatives/sub-*/ses-10*/func/trends_preproc_i2_sub-*/out.ss_review*.txt"
)

# =========================================================
# Helper Functions
# =========================================================

# Extract single scalar metric from text
extract_metric <- function(text, pattern){

  x <- str_match(
    text,
    paste0(pattern, "\\s*:\\s*(.+)")
  )

  if(is.na(x[1,2])) return(NA)

  trimws(x[1,2])
}

# Extract vector of 5 numeric values (one per condition)
extract_vector5 <- function(text, pattern){

  vals <- extract_metric(text, pattern)

  if(is.na(vals)) return(rep(NA,5))

  nums <- as.numeric(str_split(vals,"\\s+")[[1]])

  length(nums) <- 5

  nums
}

# =========================================================
# Parse QC Metrics Per Subject
# =========================================================

qc_list <- lapply(files, function(f){

  txt <- paste(readLines(f, warn=FALSE), collapse="\n")

  stim_orig <- extract_vector5(
    txt,
    "num TRs per stim \\(orig\\)"
  )

  stim_cens <- extract_vector5(
    txt,
    "num TRs censored per stim"
  )

  data.frame(

    # -------------------------------
    # Basic identifiers
    # -------------------------------
    Subject = extract_metric(txt,"subject ID"),

    # -------------------------------
    # Motion / QC metrics
    # -------------------------------
    MeanMotion = as.numeric(extract_metric(txt,"average motion \\(per TR\\)")),
    MaxMotion  = as.numeric(extract_metric(txt,"max motion displacement")),
    CensorFrac = as.numeric(extract_metric(txt,"censor fraction")),
    TRsCensored = as.numeric(extract_metric(txt,"TRs censored")),
    TSNR = as.numeric(extract_metric(txt,"TSNR average")),
    GCOR = as.numeric(extract_metric(txt,"global correlation \\(GCOR\\)")),
    DiceEPI = as.numeric(extract_metric(txt,"anat/EPI mask Dice coef")),
    DiceTemplate = as.numeric(extract_metric(txt,"anat/templ mask Dice coef")),
    DFfrac = as.numeric(extract_metric(txt,"final DF fraction")),

    # -------------------------------
    # Condition TR counts
    # Order: Anger, Disgust, Fear, Neutral, Sad
    # -------------------------------
    Anger_TR   = stim_orig[1],
    Disgust_TR = stim_orig[2],
    Fear_TR    = stim_orig[3],
    Neutral_TR = stim_orig[4],
    Sad_TR     = stim_orig[5],

    Anger_Censored   = stim_cens[1],
    Disgust_Censored = stim_cens[2],
    Fear_Censored    = stim_cens[3],
    Neutral_Censored = stim_cens[4],
    Sad_Censored     = stim_cens[5]
  )

})

qc <- bind_rows(qc_list)

# =========================================================
# Compute Condition-Level Censor Fractions
# =========================================================

qc <- qc %>%
  mutate(
    Anger_CensorFrac   = Anger_Censored / Anger_TR,
    Disgust_CensorFrac = Disgust_Censored / Disgust_TR,
    Fear_CensorFrac    = Fear_Censored / Fear_TR,
    Neutral_CensorFrac = Neutral_Censored / Neutral_TR,
    Sad_CensorFrac     = Sad_Censored / Sad_TR
  )

# =========================================================
# Condition Flags (>20% censoring)
# =========================================================

qc <- qc %>%
  mutate(

    Flag_Anger   = ifelse(Anger_CensorFrac > 0.20,1,0),
    Flag_Disgust = ifelse(Disgust_CensorFrac > 0.20,1,0),
    Flag_Fear    = ifelse(Fear_CensorFrac > 0.20,1,0),
    Flag_Neutral = ifelse(Neutral_CensorFrac > 0.20,1,0),
    Flag_Sad     = ifelse(Sad_CensorFrac > 0.20,1,0),

    Any_Condition_Flagged =
      ifelse(
        Flag_Anger + Flag_Disgust + Flag_Fear +
        Flag_Neutral + Flag_Sad > 0,
        1,0
      )
  )

# =========================================================
# Contrast-Level Flags
# =========================================================

qc <- qc %>%
  mutate(

    Flag_A_N = ifelse(Flag_Anger==1   | Flag_Neutral==1,1,0),
    Flag_D_N = ifelse(Flag_Disgust==1 | Flag_Neutral==1,1,0),
    Flag_F_N = ifelse(Flag_Fear==1    | Flag_Neutral==1,1,0),
    Flag_S_N = ifelse(Flag_Sad==1     | Flag_Neutral==1,1,0)

  )

# =========================================================
# Subject-Level Warning Flags
# =========================================================

qc <- qc %>%
  mutate(

    Flag_Motion = ifelse(MeanMotion > 0.15,1,0),
    Flag_Censor = ifelse(CensorFrac > 0.20,1,0),
    Flag_TSNR   = ifelse(TSNR < 100,1,0),
    Flag_Dice   = ifelse(DiceEPI < 0.85,1,0),

    Subject_Flagged =
      ifelse(
        Flag_Motion + Flag_Censor +
        Flag_TSNR + Flag_Dice > 0,
        1,0
      )
  )

# =========================================================
# Subject Exclusion Criteria
# =========================================================

qc <- qc %>%
  mutate(

    Exclude_Motion = ifelse(MeanMotion > 0.20,1,0),
    Exclude_Censor = ifelse(CensorFrac > 0.30,1,0),
    Exclude_TSNR   = ifelse(TSNR < 75,1,0),
    Exclude_Registration = ifelse(DiceEPI < 0.75,1,0),

    Subject_Exclude =
      ifelse(
        Exclude_Motion + Exclude_Censor +
        Exclude_TSNR + Exclude_Registration > 0,
        1,0
      )
  )

# =========================================================
# Save Output
# =========================================================

write.csv(
  qc,
  "QC_metrics_flags_exclusions_01coding.csv",
  row.names=FALSE
)

# =========================================================
# Summary Outputs
# =========================================================

print(table(qc$Subject_Flagged))
print(table(qc$Subject_Exclude))

print(table(qc$Flag_A_N))
print(table(qc$Flag_D_N))
print(table(qc$Flag_F_N))
print(table(qc$Flag_S_N))

qc %>%
  summarise(
    N = n(),
    Subjects_Flagged = sum(Subject_Flagged),
    Subjects_Excluded = sum(Subject_Exclude),
    A_N_Flagged = sum(Flag_A_N),
    D_N_Flagged = sum(Flag_D_N),
    F_N_Flagged = sum(Flag_F_N),
    S_N_Flagged = sum(Flag_S_N)
  )
