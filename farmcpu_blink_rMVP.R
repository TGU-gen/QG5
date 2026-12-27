# Skutecne FarmCPU (rMVP) a BLINK (GAPIT) - samostatne analyzy
# Vstup: snp_data_sablona.xlsx, listy data a map.
# Genotypy: 0/1/2 = pocet kopii kodovane alely.
# POZOR: ukazkova sablona obsahuje synteticka data; neni urcena
# k biologicke interpretaci ani publikacnim zaverum.

# Instalace (provedte jednou):
# install.packages(c("rMVP", "readxl", "bigmemory"))

library(rMVP)
library(readxl)
library(bigmemory)

input_file <- "snp_data_sablona.xlsx"
if (!file.exists(input_file)) {
  stop("Soubor '", input_file, "' nebyl nalezen v pracovni slozce.")
}

# ------------------------------------------------------------
# 1. Nacteni a validace vstupnich dat
# ------------------------------------------------------------
d <- as.data.frame(read_excel(input_file, sheet = "data"))
map_in <- as.data.frame(read_excel(input_file, sheet = "map"))

if (!all(c("Animal_ID", "Phenotype") %in% names(d))) {
  stop("List data musi obsahovat Animal_ID a Phenotype.")
}
if (anyNA(d$Animal_ID) || anyDuplicated(d$Animal_ID)) {
  stop("Animal_ID musi byt nepr prazdne a jedinecne.")
}
if (!is.numeric(d$Phenotype) || any(!is.finite(d$Phenotype))) {
  stop("Phenotype musi byt ciselny a bez NA/Inf.")
}

snp <- grep("^SNP_", names(d), value = TRUE)
if (!length(snp)) stop("Nebyly nalezeny sloupce SNP_...")

for (nm in snp) {
  x <- d[[nm]]
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) ||
      any(!(x %in% c(0, 1, 2)))) {
    stop("Sloupec ", nm,
         " musi obsahovat pouze ciselne davky 0, 1, 2 bez NA.")
  }
}

if (!all(c("SNP", "Chromosome", "Position") %in% names(map_in))) {
  stop("List map musi obsahovat SNP, Chromosome a Position.")
}
if (anyNA(map_in$SNP) || anyDuplicated(map_in$SNP)) {
  stop("Identifikatory SNP v mape musi byt nepr prazdne a jedinecne.")
}
if (!all(snp %in% map_in$SNP)) {
  stop("V mape chybi SNP: ", paste(setdiff(snp, map_in$SNP), collapse = ", "))
}

# Zarovnani mapy presne podle poradi SNP v datech
map <- map_in[match(snp, map_in$SNP),
              c("SNP", "Chromosome", "Position"), drop = FALSE]
map$SNP <- as.character(map$SNP)
map$Chromosome <- as.character(map$Chromosome)
map$Position <- suppressWarnings(as.numeric(map$Position))
if (anyNA(map$Chromosome) || any(!nzchar(map$Chromosome)) ||
    anyNA(map$Position) || any(!is.finite(map$Position)) ||
    any(map$Position <= 0)) {
  stop("Mapa musi mit platny Chromosome a kladne ciselne Position.")
}

# Jednotne pripraveny fenotyp a genotypy
phe <- data.frame(Taxa = as.character(d$Animal_ID),
                  Phenotype = as.numeric(d$Phenotype),
                  check.names = FALSE)
G <- as.matrix(d[, snp, drop = FALSE])
storage.mode(G) <- "double"
rownames(G) <- phe$Taxa
colnames(G) <- snp
if (nrow(G) != nrow(phe) || any(!is.finite(G)) ||
    any(!(G %in% c(0, 1, 2)))) {
  stop("Genotypova matice neni validni: ocekavam pouze davky 0/1/2.")
}
if (nrow(G) <= 5 || ncol(G) < 2) {
  stop("Pro tuto ukazku je potreba alespon 6 jedincu a 2 SNP.")
}
# GAPIT odlisuje orientaci GD podle poctu radku GM a GD;
# shodny pocet jedincu a SNP by byl v teto kontrole nejednoznacny.
if (nrow(G) == ncol(G)) {
  stop("GAPIT nedokaze pri shodnem poctu jedincu a SNP jednoznacne odlisit orientaci GD. Pouzijte datovy soubor s odlisnym poctem jedincu a markeru.")
}
if (any(apply(G, 2, function(x) length(unique(x)) < 2))) {
  warning("Nektere SNP jsou monomorfni; pred analyzou je vhodne je odstranit.")
}

# ------------------------------------------------------------
# 2. FarmCPU pres rMVP
# ------------------------------------------------------------
# rMVP 1.4.6 vyzaduje pro geno objekt big.matrix.
# as.big.matrix() v nekterych verzich nepodporuje argument dimnames.
geno_rMVP <- bigmemory::as.big.matrix(G, type = "double")
stopifnot(inherits(geno_rMVP, "big.matrix"))
stopifnot(nrow(geno_rMVP) == nrow(phe), ncol(geno_rMVP) == nrow(map))

message("Spoustim FarmCPU pres rMVP...")
fit_farmcpu <- rMVP::MVP(
  phe = phe,
  geno = geno_rMVP,
  map = map,
  method = "FarmCPU",
  ncpus = 1,
  file.output = FALSE
)

# ------------------------------------------------------------
# 3. BLINK samostatne pres GAPIT (nikoli pres rMVP)
# ------------------------------------------------------------
# GAPIT prijima GD: prvni sloupec Taxa, dalsi sloupce SNP.
# GM: sloupce SNP, Chromosome, Position.
# GAPIT dokumentuje model="Blink" pro BLINK.
# Funkce GAPIT se nacte z oficialniho repozitare GAPIT.

if (!requireNamespace("utils", quietly = TRUE)) {
  stop("Balicek utils neni dostupny.")
}

if (!exists("GAPIT", mode = "function", inherits = TRUE)) {
  gapit_source <- paste0(
    "https://raw.githubusercontent.com/jiabowang/GAPIT/",
    "refs/heads/master/gapit_functions.txt"
  )
  message("Nacitam funkce GAPIT z oficialniho repozitare...")
  source(gapit_source, local = .GlobalEnv)
}
if (!exists("GAPIT", mode = "function", inherits = TRUE)) {
  stop("Funkce GAPIT nebyla po nacteni zdrojoveho souboru nalezena.")
}

GD <- data.frame(Taxa = phe$Taxa, G, check.names = FALSE)
GM <- data.frame(
  SNP = map$SNP,
  Chromosome = map$Chromosome,
  Position = map$Position,
  check.names = FALSE
)
Y_GAPIT <- data.frame(Taxa = phe$Taxa,
                      Phenotype = phe$Phenotype,
                      check.names = FALSE)

stopifnot(identical(GD$Taxa, Y_GAPIT$Taxa))
stopifnot(identical(names(GD)[-1], GM$SNP))

# Pocet PC je omezen poctem jedincu; 3 PC jsou vychozi maximum ukazky.
n_pc <- min(3L, nrow(Y_GAPIT) - 2L)

message("Spoustim BLINK pres GAPIT...")
fit_blink <- GAPIT(
  Y = Y_GAPIT,
  GD = GD,
  GM = GM,
  model = "Blink",
  PCA.total = n_pc,
  file.output = TRUE
)

# ------------------------------------------------------------
# 4. Kontrola vystupu
# ------------------------------------------------------------
message("Analyzy dokonceny.")
message("FarmCPU: objekt fit_farmcpu (rMVP)")
message("BLINK: objekt fit_blink (GAPIT)")
str(fit_farmcpu, max.level = 2)
str(fit_blink, max.level = 2)

# Vysledkove soubory GAPIT jsou vytvoreny v pracovni slozce.
# Pro interpretaci pouzijte prislusne GAPIT vystupy a kontrolujte
# shodu SNP, chromozomu a pozic s puvodni mapou.

###################################################
# zobrazení výsledků GWAS
# Spustit AŽ PO farmcpu_blink_rMVP.R (potřebuje objekty fit_farmcpu a fit_blink)
# Spustit AŽ PO farmcpu_blink_rMVP.R (potřebuje objekty fit_farmcpu a fit_blink)
###################################################

# FarmCPU: sloupce matice jsou efekt, směrodatná chyba, P-hodnota
f <- fit_farmcpu$farmcpu.results
farm <- data.frame(SNP = fit_farmcpu$map$SNP,
                   chr = fit_farmcpu$map$Chromosome,
                   pozice = fit_farmcpu$map$Position,
                   efekt_FarmCPU = as.numeric(f[, 1]),
                   P_FarmCPU = as.numeric(f[, 3]))

# BLINK (GAPIT): tabulka GWAS
b <- fit_blink$GWAS
blink <- data.frame(SNP = b$SNP, P_BLINK = as.numeric(b$P.value))

# Spojení podle názvu SNP (ne podle pořadí)
res <- merge(farm, blink, by = "SNP", sort = FALSE)
res <- res[order(as.numeric(res$chr), res$pozice), ]

prah <- 0.05 / nrow(res)                       # Bonferroni
res$vyznamny_FarmCPU <- res$P_FarmCPU < prah
res$vyznamny_BLINK   <- res$P_BLINK < prah

cat("Bonferroniho práh:", signif(prah, 3), "\n")
cat("Významných SNP: FarmCPU", sum(res$vyznamny_FarmCPU, na.rm = TRUE),
    "| BLINK", sum(res$vyznamny_BLINK, na.rm = TRUE), "\n\n")
print(head(res[order(res$P_FarmCPU), ], 10), row.names = FALSE)

# Manhattan ploty pod sebou
op <- par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
ymax <- max(-log10(c(res$P_FarmCPU, res$P_BLINK, prah)), na.rm = TRUE) * 1.1
for (m in c("FarmCPU", "BLINK")) {
  p <- res[[paste0("P_", m)]]
  plot(-log10(p), pch = 19, ylim = c(0, ymax),
       col = ifelse(p < prah, "#D55E00",
                    ifelse(as.numeric(res$chr) %% 2 == 1, "#1F4E5F", "#9CC3D1")),
       main = m, xlab = "SNP podle chromozomu a pozice", ylab = "-log10(P)")
  abline(h = -log10(prah), col = "#D55E00", lty = 2)
}
par(op)

# Export přímo do Excelu (.xlsx)
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
writexl::write_xlsx(
  list(vsechny_SNP = res,
       top10_FarmCPU = head(res[order(res$P_FarmCPU), ], 10),
       top10_BLINK = head(res[order(res$P_BLINK), ], 10),
       prah = data.frame(pocet_SNP = nrow(res), Bonferroni_P = prah)),
  "vysledky_GWAS.xlsx")
cat("Uloženo:", file.path(getwd(), "vysledky_GWAS.xlsx"), "\n")
