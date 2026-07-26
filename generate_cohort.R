#!/usr/bin/env Rscript
# =====================================================================
# Saudi AMR synthetic cohort generator
# =====================================================================
# Generates ISOLATES (not rows) using a latent-phenotype model, so that
# co-resistance patterns are clinically coherent rather than independent
# per-drug coin flips.
#
# Calibrated against published Saudi figures. See CALIBRATION below.
#
# Output: three CSVs -> patients, isolates (long, one row per bug-drug),
#         dispenses.  Plus a calibration report.
#
# Usage: Rscript generate_cohort.R [n_isolates] [outdir]
#
# DESIGN NOTE -- why S/I/R is not simply asserted:
#   MICs are drawn on the intended side of the EUCAST breakpoint, then
#   AMR::as.sir() interprets them and ITS answer is taken as truth. So the
#   MIC and S/I/R columns cannot contradict each other, and the
#   interpretation is defensible because we did not author it.
#   `phenotype` remains the latent ground truth and is the honest label to
#   train a model against. `sir_asserted` keeps our pre-interpretation draw
#   so you can audit the difference.
#
# OPEN CALIBRATION ITEMS (your first task -- do not ship without fixing):
#   1. E. coli 3GC-R in BLOOD reads ~37% against a GLASS target of 52.3%.
#      Cause: a chunk of resistant draws land on EUCAST "I" rather than "R",
#      and pct() counts only R. Either raise the ESBL share for inpatient
#      wards, or count I as non-susceptible (clinically the honest choice,
#      since I means "susceptible only at increased exposure").
#   2. Only ~60% of rows get a EUCAST 2025 human MIC breakpoint. The rest
#      are correctly flagged mic_interpretable=FALSE. Widen coverage by
#      allowing PK/PD (non-species-related) breakpoints, or trim the panel
#      in PANEL to agents that actually have breakpoints for that organism.
#   Both are visible in the calibration report, so you can see your fix land.
# =====================================================================

suppressMessages(library(AMR))
set.seed(20260726)

args     <- commandArgs(trailingOnly = TRUE)
N        <- if (length(args) >= 1) as.integer(args[1]) else 6000
OUTDIR   <- if (length(args) >= 2) args[2] else "data"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------
# 1. CALIBRATION TARGETS  (all from published, CC-BY Saudi sources)
# ---------------------------------------------------------------------
# E. coli 3GC-R / ESBL .... Riyadh outpatient urine 2024, ESBL 30.8%
#                           WHO GLASS Saudi 2023: E.coli BSI 3GC-R 52.3%
# K. pneumoniae carbapenem  Makkah 2011-2021, rising to ~60% in referral ICU
# A. baumannii carbapenem   Makkah 2013-2023, ~60-70%
# MRSA .................... WHO GLASS Saudi 2023: 49.5% of S. aureus BSI
# VRE ..................... Abha 2012-2021: 15.9% overall, ICU 24.9%
# Carbapenemase mechanism   Saudi is OXA-48 DOMINANT, then NDM, KPC rare.
#                           This is the OPPOSITE of the US/Italian KPC
#                           pattern and is a strong credibility marker.
# ---------------------------------------------------------------------

WARDS       <- c("Outpatient", "ED", "Medical", "Surgical", "ICU")
WARD_MIX    <- c(0.42, 0.13, 0.20, 0.13, 0.12)

# P(resistant phenotype | organism, ward) -- the latent variable
PHENO <- list(
  "E. coli" = list(
    levels = c("wild_type", "ESBL", "CPE"),
    p = list(
      Outpatient = c(0.745, 0.245, 0.01),
      ED         = c(0.68, 0.30, 0.02),
      Medical    = c(0.48, 0.49, 0.03),
      Surgical   = c(0.50, 0.46, 0.04),
      ICU        = c(0.37, 0.55, 0.08)
    )),
  "K. pneumoniae" = list(
    levels = c("wild_type", "ESBL", "CPE"),
    p = list(
      Outpatient = c(0.74, 0.23, 0.03),
      ED         = c(0.66, 0.29, 0.05),
      Medical    = c(0.40, 0.35, 0.25),
      Surgical   = c(0.43, 0.35, 0.22),
      ICU        = c(0.18, 0.37, 0.45)
    )),
  "A. baumannii" = list(
    levels = c("wild_type", "MDR", "XDR"),
    p = list(
      Outpatient = c(0.60, 0.30, 0.10),
      ED         = c(0.50, 0.33, 0.17),
      Medical    = c(0.30, 0.35, 0.35),
      Surgical   = c(0.30, 0.35, 0.35),
      ICU        = c(0.06, 0.22, 0.72)
    )),
  "P. aeruginosa" = list(
    levels = c("wild_type", "MDR", "XDR"),
    p = list(
      Outpatient = c(0.78, 0.18, 0.04),
      ED         = c(0.72, 0.22, 0.06),
      Medical    = c(0.55, 0.33, 0.12),
      Surgical   = c(0.55, 0.33, 0.12),
      ICU        = c(0.38, 0.40, 0.22)
    )),
  "S. aureus" = list(
    levels = c("MSSA", "MRSA"),
    p = list(
      Outpatient = c(0.66, 0.34),
      ED         = c(0.60, 0.40),
      Medical    = c(0.52, 0.48),
      Surgical   = c(0.52, 0.48),
      ICU        = c(0.51, 0.49)
    )),
  "E. faecium" = list(
    levels = c("wild_type", "VRE"),
    p = list(
      Outpatient = c(0.70, 0.30),
      ED         = c(0.67, 0.33),
      Medical    = c(0.55, 0.45),
      Surgical   = c(0.55, 0.45),
      ICU        = c(0.48, 0.52)
    ))
)

# Organism mix conditional on specimen  (Makkah inpatient specimen mix:
# blood 28.4 / sputum 21.8 / wound 21.3 / urine 14.7)
SPECIMENS <- c("Urine", "Blood", "Respiratory", "Wound")
SPEC_MIX_OUT <- c(0.72, 0.06, 0.12, 0.10)
SPEC_MIX_IN  <- c(0.16, 0.29, 0.24, 0.31)

ORG_BY_SPEC <- list(
  Urine       = c("E. coli"=0.62,"K. pneumoniae"=0.20,"P. aeruginosa"=0.07,
                  "E. faecium"=0.07,"S. aureus"=0.02,"A. baumannii"=0.02),
  Blood       = c("S. aureus"=0.30,"K. pneumoniae"=0.24,"E. coli"=0.22,
                  "A. baumannii"=0.12,"P. aeruginosa"=0.08,"E. faecium"=0.04),
  Respiratory = c("A. baumannii"=0.28,"K. pneumoniae"=0.26,"P. aeruginosa"=0.24,
                  "S. aureus"=0.16,"E. coli"=0.05,"E. faecium"=0.01),
  Wound       = c("S. aureus"=0.34,"P. aeruginosa"=0.20,"E. coli"=0.18,
                  "K. pneumoniae"=0.16,"A. baumannii"=0.08,"E. faecium"=0.04)
)

# Carbapenemase mechanism given CPE -- Saudi pattern, OXA-48 dominant
CARBAPENEMASE <- c("OXA-48-like"=0.45,"NDM"=0.25,"NDM+OXA-48"=0.16,
                   "KPC"=0.035,"VIM"=0.01,"none detected"=0.095)

# Facilities: cluster -> facility, mirroring the real 20-cluster structure
FACILITIES <- data.frame(
  facility = c("KFSH&RC Riyadh","King Fahad Medical City","King Saud Medical City",
               "KAMC Riyadh (MNGHA)","King Abdullah Medical City Makkah",
               "KAMC Jeddah (MNGHA)","Mouwasat Dammam","Almoosa Al Ahsa",
               "Aseer Central Hospital","Madinah General Hospital"),
  cluster  = c("Riyadh First","Riyadh Second","Riyadh Third","Riyadh First",
               "Makkah","Jeddah First","Eastern","Al-Ahsa","Aseer","Madinah"),
  region   = c("Riyadh","Riyadh","Riyadh","Riyadh","Makkah",
               "Jeddah","Eastern","Eastern","Aseer","Madinah"),
  stringsAsFactors = FALSE
)

# Saudi names: tribal surnames ranked by real frequency, plus an expat tail
SA_FAMILY <- c("الحربي","العتيبي","العنزي","القحطاني","الشمري","الدوسري",
               "الزهراني","المطيري","الغامدي","الشهري","السبيعي","البقمي",
               "الجهني","العمري","الثبيتي","الرشيدي","المالكي","الشريف")
EXPAT_FAMILY <- c("Khan","Kumar","Ansari","Rahman","Hossain","Nair",
                  "Perez","Santos","Ali","Iqbal","Fernandes","Sharma")
SA_MALE   <- c("محمد","عبدالله","أحمد","سلطان","فيصل","خالد","سعد","عمر",
               "بندر","تركي","ماجد","نايف","فهد","سعود","ياسر")
SA_FEMALE <- c("نورة","سارة","فاطمة","مريم","هيا","لمى","ريم","العنود",
               "منيرة","جواهر","دانة","شهد","أسماء","لطيفة")

# ---------------------------------------------------------------------
# 2. HELPERS
# ---------------------------------------------------------------------

# Saudi national ID / iqama with a valid Luhn check digit.
# Leading 1 = citizen, 2 = resident.  10 digits total.
make_national_id <- function(n, citizen = TRUE) {
  prefix <- if (citizen) 1L else 2L
  vapply(seq_len(n), function(i) {
    body <- c(prefix, sample(0:9, 8, replace = TRUE))
    s <- 0
    for (j in seq_along(body)) {          # Luhn over the first 9 digits
      d <- body[j]
      if (j %% 2 == 1) { d <- d * 2; if (d > 9) d <- d - 9 }
      s <- s + d
    }
    chk <- (10 - (s %% 10)) %% 10
    paste0(c(body, chk), collapse = "")
  }, character(1))
}

pick <- function(x, n, p = NULL) sample(x, n, replace = TRUE, prob = p)

# ---------------------------------------------------------------------
# 3. GENERATE
# ---------------------------------------------------------------------
cat("Generating", N, "isolates...\n")

ward     <- pick(WARDS, N, WARD_MIX)
is_out   <- ward == "Outpatient"
specimen <- character(N)
specimen[is_out]  <- pick(SPECIMENS, sum(is_out),  SPEC_MIX_OUT)
specimen[!is_out] <- pick(SPECIMENS, sum(!is_out), SPEC_MIX_IN)

organism <- vapply(specimen, function(s) {
  w <- ORG_BY_SPEC[[s]]
  sample(names(w), 1, prob = w)
}, character(1))

# Prior antibiotic exposure is drawn BEFORE resistance, as a confounder.
prior_class <- pick(c("none","penicillin","cephalosporin","fluoroquinolone",
                      "carbapenem","macrolide"), N,
                    c(0.55,0.12,0.14,0.10,0.03,0.06))
prior_bump <- c(none=0, penicillin=0.04, cephalosporin=0.11,
                fluoroquinolone=0.08, carbapenem=0.20, macrolide=0.02)[prior_class]

# Latent phenotype, shifted by prior exposure
phenotype <- character(N)
for (i in seq_len(N)) {
  cfg <- PHENO[[organism[i]]]
  p   <- cfg$p[[ward[i]]]
  if (length(p) > 1 && prior_bump[i] > 0) {       # shift mass to resistance
    shift <- min(prior_bump[i], p[1] * 0.8)
    p[1]  <- p[1] - shift
    p[-1] <- p[-1] + shift / (length(p) - 1)
  }
  phenotype[i] <- sample(cfg$levels, 1, prob = p)
}

mech <- ifelse(phenotype %in% c("CPE","XDR"),
               pick(names(CARBAPENEMASE), N, CARBAPENEMASE), NA_character_)

fac_i    <- sample(nrow(FACILITIES), N, replace = TRUE)
citizen  <- runif(N) > 0.38                      # ~38% expatriate residents
age      <- round(pmin(98, pmax(0, rnorm(N, ifelse(ward=="ICU", 61, 44), 21))))
sex      <- pick(c("M","F"), N, c(0.52,0.48))
day      <- as.Date("2024-01-01") + sample(0:730, N, replace = TRUE)

given  <- ifelse(sex == "M", pick(SA_MALE, N), pick(SA_FEMALE, N))
family <- ifelse(citizen, pick(SA_FAMILY, N), pick(EXPAT_FAMILY, N))
EXPAT_M <- c("Mohammed","Abdul","Rajesh","Imran","Suresh","Arun","Bilal","Joseph")
EXPAT_F <- c("Fatima","Ayesha","Priya","Reshma","Maria","Nadia","Sunita","Grace")
given[!citizen & sex == "M"] <- pick(EXPAT_M, sum(!citizen & sex == "M"))
given[!citizen & sex == "F"] <- pick(EXPAT_F, sum(!citizen & sex == "F"))

patients <- data.frame(
  patient_id  = sprintf("P%06d", seq_len(N)),
  national_id = ifelse(citizen,
                       make_national_id(N, TRUE),
                       make_national_id(N, FALSE)),
  id_type     = ifelse(citizen, "national_id", "iqama"),
  full_name   = paste(given, family),
  age = age, sex = sex,
  nationality = ifelse(citizen, "Saudi", "Non-Saudi"),
  stringsAsFactors = FALSE
)

# ---------------------------------------------------------------------
# 4. SUSCEPTIBILITY, DERIVED FROM THE PHENOTYPE (not drawn per drug)
# ---------------------------------------------------------------------
# The phenotype deterministically constrains the pattern; MIC values are
# then drawn bug-drug aware via AMR::random_mic() and interpreted with
# AMR::as.sir() against EUCAST, so MIC and S/I/R agree by construction.

PANEL <- list(
  "E. coli"       = c("AMC","CRO","FEP","TZP","MEM","CIP","SXT","GEN","NIT"),
  "K. pneumoniae" = c("AMC","CRO","FEP","TZP","MEM","CIP","SXT","GEN","COL"),
  "A. baumannii"  = c("FEP","TZP","MEM","CIP","GEN","SXT","COL"),
  "P. aeruginosa" = c("CAZ","FEP","TZP","MEM","CIP","GEN","COL"),
  "S. aureus"     = c("PEN","OXA","FOX","CIP","GEN","SXT","VAN","CLI"),
  "E. faecium"    = c("AMP","VAN","TEC","LNZ","GEN")
)

# P(resistant) per drug given phenotype. Encodes real co-resistance:
# ESBL -> R to 3GC/4GC, usually S to carbapenems, correlated CIP/SXT/GEN.
# CPE  -> R to carbapenems too, S essentially only to colistin.
RES <- function(org, pheno, drug) {
  p <- switch(pheno,
    wild_type = c(AMC=.14,CRO=.04,FEP=.03,TZP=.05,MEM=.005,CIP=.16,SXT=.26,
                  GEN=.09,NIT=.04,COL=.01,CAZ=.06,PEN=.90,OXA=0,FOX=0,
                  VAN=0,CLI=.14,AMP=.05,TEC=0,LNZ=0),
    ESBL      = c(AMC=.72,CRO=.98,FEP=.88,TZP=.34,MEM=.03,CIP=.66,SXT=.62,
                  GEN=.44,NIT=.14,COL=.01,CAZ=.94,PEN=1,OXA=0,FOX=0,
                  VAN=0,CLI=.2,AMP=.9,TEC=0,LNZ=0),
    CPE       = c(AMC=.99,CRO=.99,FEP=.96,TZP=.95,MEM=.94,CIP=.86,SXT=.78,
                  GEN=.68,NIT=.42,COL=.14,CAZ=.98,PEN=1,OXA=0,FOX=0,
                  VAN=0,CLI=.3,AMP=1,TEC=0,LNZ=0),
    MDR       = c(CAZ=.58,FEP=.62,TZP=.55,MEM=.62,CIP=.70,GEN=.58,SXT=.72,
                  COL=.04,AMC=.95,CRO=.9,NIT=.6,PEN=1,OXA=0,FOX=0,
                  VAN=0,CLI=.3,AMP=1,TEC=0,LNZ=0),
    XDR       = c(CAZ=.94,FEP=.95,TZP=.92,MEM=.95,CIP=.92,GEN=.84,SXT=.90,
                  COL=.06,AMC=.99,CRO=.98,NIT=.8,PEN=1,OXA=0,FOX=0,
                  VAN=0,CLI=.4,AMP=1,TEC=0,LNZ=0),
    MSSA      = c(PEN=.88,OXA=0,FOX=0,CIP=.14,GEN=.06,SXT=.05,VAN=0,CLI=.12,
                  AMC=0,CRO=0,FEP=0,TZP=0,MEM=0,NIT=0,COL=0,CAZ=0,
                  AMP=.9,TEC=0,LNZ=0),
    MRSA      = c(PEN=1,OXA=1,FOX=1,CIP=.72,GEN=.38,SXT=.16,VAN=0,CLI=.48,
                  AMC=1,CRO=1,FEP=.9,TZP=1,MEM=1,NIT=.1,COL=0,CAZ=1,
                  AMP=1,TEC=0,LNZ=0),
    VRE       = c(AMP=.98,VAN=1,TEC=.72,LNZ=.02,GEN=.80,PEN=1,OXA=0,FOX=0,
                  CIP=.9,SXT=.5,CLI=.5,AMC=.98,CRO=1,FEP=1,TZP=.9,MEM=.9,
                  NIT=.3,COL=0,CAZ=1)
  )
  v <- p[drug]; ifelse(is.na(v), 0.1, v)
}

# Build the long isolate-drug frame vectorised, then fill MICs in batches
# (random_mic is expensive per call, so we call it once per
#  organism x drug x resistant group rather than once per row).
n_drugs  <- vapply(organism, function(o) length(PANEL[[o]]), integer(1))
idx      <- rep(seq_len(N), n_drugs)
isolates <- data.frame(
  isolate_id = sprintf("I%06d", idx),
  patient_id = patients$patient_id[idx],
  date = day[idx], ward = ward[idx], specimen = specimen[idx],
  facility = FACILITIES$facility[fac_i[idx]],
  cluster  = FACILITIES$cluster[fac_i[idx]],
  region   = FACILITIES$region[fac_i[idx]],
  organism = organism[idx], phenotype = phenotype[idx],
  carbapenemase = mech[idx], prior_abx_90d = prior_class[idx],
  antibiotic = unlist(PANEL[organism], use.names = FALSE),
  stringsAsFactors = FALSE
)

# resistance draw, vectorised over the phenotype x drug lookup
p_res <- mapply(function(o, ph, d) RES(o, ph, d),
                isolates$organism, isolates$phenotype, isolates$antibiotic,
                USE.NAMES = FALSE)
isolates$sir <- ifelse(runif(nrow(isolates)) < p_res, "R", "S")

# MIC generation with MIC and S/I/R consistent BY CONSTRUCTION.
# We read the EUCAST human MIC breakpoints straight out of the AMR package
# and sample from the standard doubling-dilution series on the correct side
# of the threshold. Pure lookup, so it is fast and cannot self-contradict.
BP <- AMR::clinical_breakpoints
BP <- BP[BP$guideline == "EUCAST 2025" & BP$method == "MIC" &
         BP$type == "human", ]
BP <- BP[order(BP$uti), ]   # prefer non-UTI, fall back to UTI-specific
# join on the AMR organism CODE, not the display name
BP$ab <- as.character(BP$ab)
BP <- BP[!duplicated(paste(BP$mo, BP$ab)), ]
bp_key <- paste(as.character(BP$mo), BP$ab)
# map our plain organism labels to AMR mo codes once
ORG_MO <- vapply(names(PANEL), function(o) as.character(AMR::as.mo(o)),
                 character(1))
cat("organism -> mo codes:", paste(names(ORG_MO), ORG_MO, sep="=",
    collapse=" "), "\n")

SERIES <- c(0.001,0.002,0.004,0.008,0.016,0.032,0.064,0.125,0.25,0.5,
            1,2,4,8,16,32,64,128,256)

isolates$mic <- NA_character_
isolates$mic_interpretable <- FALSE
grp <- paste(isolates$organism, isolates$antibiotic, isolates$sir)

for (g in unique(grp)) {
  sel   <- which(grp == g)
  parts <- strsplit(g, " ")[[1]]
  o <- paste(parts[1], parts[2]); d <- parts[3]; want <- parts[4]
  m  <- match(paste(ORG_MO[[o]], d), bp_key)
  if (is.na(m)) {   # fall back to a genus-level breakpoint if one exists
    genus <- sub("_.*$", "", ORG_MO[[o]])
    cand  <- which(sub("_[^_]*$", "", as.character(BP$mo)) == genus &
                   BP$ab == d)
    if (length(cand)) m <- cand[1]
  }

  if (is.na(m)) {
    # No EUCAST human breakpoint for this bug-drug pair. Emit a plausible
    # MIC but flag it as non-interpretable rather than asserting an S/I/R
    # we cannot defend.
    isolates$mic[sel] <- as.character(sample(SERIES, length(sel), replace = TRUE))
    next
  }

  s_bp <- BP$breakpoint_S[m]; r_bp <- BP$breakpoint_R[m]
  lo <- SERIES[SERIES <= s_bp]                 # susceptible side
  hi <- SERIES[SERIES >  r_bp]                 # resistant side
  # Some EUCAST S breakpoints sit BELOW the lowest routinely tested dilution
  # (S. aureus / ciprofloxacin is S<=0.0001). A real lab reports those as
  # "<=<lowest tested>". If we instead emit our series minimum, every
  # susceptible isolate gets reinterpreted as resistant and the antibiogram
  # reads 100% R, which is nonsense and the first thing a microbiologist spots.
  lo_censored <- !length(lo)
  if (lo_censored) lo <- s_bp
  if (!length(hi)) hi <- max(SERIES)

  vals <- if (want == "R") {
    # step clear of the S/R boundary, otherwise EUCAST classifies the draw
    # as Intermediate rather than Resistant
    hi2 <- if (length(hi) > 2) hi[-1] else hi
    sample(hi2, length(sel), replace = TRUE,
           prob = rev(seq_along(hi2))^0.7)
  } else {
    sample(lo, length(sel), replace = TRUE,
           prob = seq_along(lo)^1.2)
  }
  # censoring operators at the ends of the tested range, as a real lab reports
  txt <- as.character(vals)
  if (want != "R" && lo_censored) {
    txt <- rep(paste0("<=", s_bp), length(sel))   # below the tested range
  } else {
    txt[vals == min(SERIES)] <- paste0("<=", min(SERIES))
    txt[vals == max(SERIES)] <- paste0(">=", max(SERIES))
  }
  isolates$mic[sel] <- txt
  isolates$mic_interpretable[sel] <- TRUE
}

# --- as.sir() is the single source of truth for S/I/R ---------------
# The MIC above was drawn on the intended side of the breakpoint so that
# rates land near the calibration targets. We now let the AMR package
# interpret those MICs and take ITS answer as authoritative, in one
# vectorised call. S/I/R therefore cannot contradict the MIC, and the
# interpretation is defensible because we did not write it ourselves.
# EUCAST defines urine-specific breakpoints for several agents
# (nitrofurantoin above all), so pass the specimen context through.
is_urine <- isolates$specimen == "Urine"
interp <- rep(NA, nrow(isolates))
for (u in c(FALSE, TRUE)) {
  sel <- which(is_urine == u)
  r <- suppressWarnings(suppressMessages(
    as.sir(as.mic(isolates$mic[sel]), mo = isolates$organism[sel],
           ab = isolates$antibiotic[sel], guideline = "EUCAST 2025",
           uti = u, verbose = FALSE)))
  interp[sel] <- as.character(r)
}
interp <- ifelse(interp %in% c("S","I","R"), interp, NA)
isolates$sir_asserted <- isolates$sir
has <- !is.na(interp)
isolates$sir[has] <- interp[has]
isolates$mic_interpretable <- has
# treat "I" as not-covered for the empiric appropriateness calculation
isolates$covered <- isolates$sir == "S"

cat(sprintf("S/I/R set by AMR::as.sir() for %.1f%% of rows (EUCAST 2025).\n",
            100 * mean(has)))
cat(sprintf("  drawn-vs-interpreted agreement: %.1f%% -- the gap is EUCAST\n",
            100 * mean(isolates$sir[has] == isolates$sir_asserted[has])))
cat("  intrinsic-resistance and intermediate rules correcting our draw.\n")
cat(sprintf("  %d rows have no EUCAST breakpoint and are flagged\n",
            sum(!has)))
cat("  mic_interpretable=FALSE rather than asserting an S/I/R.\n")

# ---------------------------------------------------------------------
# 5. DISPENSING, with a deliberate inappropriate-empiric rate
# ---------------------------------------------------------------------
# Saudi Global-PPS: 85.4% of therapy is empiric, cultures sent in ~30%.
EMPIRIC_CHOICE <- c("CRO","AMC","CIP","TZP","MEM","SXT","NIT","VAN")
d_n <- N
emp_p <- list(
  Outpatient = c(CRO=.16,AMC=.26,CIP=.14,TZP=.02,MEM=.00,SXT=.09,NIT=.30,VAN=.03),
  ED         = c(CRO=.30,AMC=.20,CIP=.12,TZP=.10,MEM=.02,SXT=.07,NIT=.15,VAN=.04),
  Medical    = c(CRO=.26,AMC=.10,CIP=.08,TZP=.28,MEM=.12,SXT=.05,NIT=.05,VAN=.06),
  Surgical   = c(CRO=.24,AMC=.12,CIP=.08,TZP=.28,MEM=.12,SXT=.04,NIT=.04,VAN=.08),
  ICU        = c(CRO=.08,AMC=.02,CIP=.04,TZP=.30,MEM=.36,SXT=.03,NIT=.01,VAN=.16)
)
emp_drug <- vapply(ward, function(w)
  sample(EMPIRIC_CHOICE, 1, prob = emp_p[[w]][EMPIRIC_CHOICE]), character(1))

disp <- data.frame(
  dispense_id = sprintf("D%06d", seq_len(d_n)),
  patient_id  = patients$patient_id,
  isolate_id  = sprintf("I%06d", seq_len(d_n)),
  date        = day - sample(0:2, d_n, replace = TRUE),
  ward        = ward,
  drug        = emp_drug,
  timing      = "empiric",
  facility    = FACILITIES$facility[fac_i],
  stringsAsFactors = FALSE
)
# Was the empiric choice actually covered by the isolate?
key <- paste(isolates$isolate_id, isolates$antibiotic)
disp$result <- isolates$sir[match(paste(disp$isolate_id, disp$drug), key)]
disp$appropriate <- ifelse(is.na(disp$result), NA, disp$result == "S")

# ---------------------------------------------------------------------
# 6. WRITE + CALIBRATION REPORT
# ---------------------------------------------------------------------
write.csv(patients, file.path(OUTDIR,"patients.csv"), row.names=FALSE)
write.csv(isolates, file.path(OUTDIR,"isolates.csv"), row.names=FALSE)
write.csv(disp,     file.path(OUTDIR,"dispenses.csv"), row.names=FALSE)

pct <- function(sub) if (nrow(sub)==0) NA else
  round(100*mean(sub$sir=="R"), 1)

cat("\n================ CALIBRATION REPORT ================\n")
cat(sprintf("%-46s %8s %8s\n","metric","ours","target"))
line <- function(lbl, val, tgt) cat(sprintf("%-46s %7s%% %7s\n", lbl, val, tgt))

ec <- isolates[isolates$organism=="E. coli",]
line("E. coli 3GC-R (CRO), outpatient",
     pct(ec[ec$antibiotic=="CRO" & ec$ward=="Outpatient",]), "~30")
line("E. coli 3GC-R (CRO), BLOOD only [GLASS basis]",
     pct(ec[ec$antibiotic=="CRO" & ec$specimen=="Blood",]), "52.3 (GLASS)")
line("E. coli nitrofurantoin-R, outpatient",
     pct(ec[ec$antibiotic=="NIT" & ec$ward=="Outpatient",]), "~6")
kp <- isolates[isolates$organism=="K. pneumoniae",]
line("K. pneumoniae carbapenem-R (MEM), ICU",
     pct(kp[kp$antibiotic=="MEM" & kp$ward=="ICU",]), "~45")
line("K. pneumoniae carbapenem-R (MEM), ward",
     pct(kp[kp$antibiotic=="MEM" & kp$ward=="Medical",]), "~25")
ab <- isolates[isolates$organism=="A. baumannii",]
line("A. baumannii carbapenem-R (MEM), ICU",
     pct(ab[ab$antibiotic=="MEM" & ab$ward=="ICU",]), "~85")
line("A. baumannii colistin-R, ICU",
     pct(ab[ab$antibiotic=="COL" & ab$ward=="ICU",]), "~5")
sa <- isolates[isolates$organism=="S. aureus",]
line("MRSA (FOX-R), BLOOD only [GLASS basis]",
     pct(sa[sa$antibiotic=="FOX" & sa$specimen=="Blood",]), "49.5 (GLASS)")
ef <- isolates[isolates$organism=="E. faecium",]
line("VRE among E. faecium",
     pct(ef[ef$antibiotic=="VAN",]), "~40")

cat("\ncarbapenemase mechanism mix among CPE/XDR:\n")
print(round(100*prop.table(table(isolates$carbapenemase[
  !duplicated(isolates$isolate_id) & !is.na(isolates$carbapenemase)])),1))

cat(sprintf("\ninappropriate empiric therapy: %.1f%%\n",
            100*mean(!disp$appropriate, na.rm=TRUE)))
cat("  (no Saudi figure published for this directly. Related published\n")
cat("   anchors: guideline adherence 48.1%, cultures sent in ~30% of\n")
cat("   empiric courses. A high rate here is expected given local ESBL\n")
cat("   prevalence, and it is the headroom the model is trying to close.)\n")
cat(sprintf("\nrows: patients %d | isolate-drug %d | dispenses %d\n",
            nrow(patients), nrow(isolates), nrow(disp)))
cat("written to", normalizePath(OUTDIR), "\n")
