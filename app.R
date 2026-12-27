# ===================================================================
# INTERAKTIVNÍ SHINY APLIKACE: GWAS - asociační analýzy (QG 5) - verze 1.0
# Vychází z textu "Asociační analýza celogenomových dat (GWAS)" (T. Urban, MENDELU)
# Závislosti: pouze shiny a ggplot2 (shinythemes volitelně)
# ===================================================================


library(shiny); library(ggplot2); library(rrBLUP)
app_theme <- if (requireNamespace("shinythemes", quietly = TRUE)) shinythemes::shinytheme("united")
app_version <- "1.0"
COL <- c(A = "#1F4E5F", D = "#D55E00", G = "#9CC3D1", E = "#7B3294",
         I = "#8C2D04", P = "#1F4E5F", GE = "#C98A00")

# -------------------------------------------------------------------
# LOGO (jako v QG_5; soubor www/logo.png je volitelný)
# -------------------------------------------------------------------
logo_soubor <- "logo.png"
logo_odkaz  <- "https://umfgz.af.mendelu.cz"
logo_text   <- "MENDELU"
logo_vyska  <- 36

vytvor_logo_html <- function() {
  obsah <- if (file.exists(file.path("www", logo_soubor))) {
    tags$img(src = logo_soubor, alt = logo_text, style = paste0("height: ", logo_vyska, "px;"))
  } else {
    logo_text
  }
  as.character(tags$a(href = logo_odkaz, target = "_blank", rel = "noopener noreferrer",
                      class = "navbar-logo", title = logo_text, obsah))
}

js_string <- function(x) {
  # bezpečné vložení řetězce do JavaScriptu bez závislosti na jsonlite
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", " ", x)
  paste0("\"", x, "\"")
}

logo_js <- paste0(
  "var logoHtml = ", js_string(vytvor_logo_html()), ";\n",
  "$(function() { $('.navbar > .container-fluid').first().append(logoHtml); });"
)

app_css <- "
.navbar-logo { position: absolute; right: 15px; top: 0; height: 56px; display: flex;
  align-items: center; z-index: 1100; color: #fff; font-weight: bold; text-decoration: none; }
.navbar-logo:hover, .navbar-logo:focus { opacity: 0.85; color: #fff; text-decoration: none; }
@media (max-width: 767px) { .navbar-logo { right: 60px; } }
.formula-box { background-color: #F4F7F8; border: 1px solid #1F4E5F; border-radius: 6px;
  padding: 10px 14px; margin: 10px 0; font-family: 'Segoe UI', Arial, sans-serif; line-height: 1.7; }
.vbox { display: inline-block; min-width: 118px; margin: 4px 6px 4px 0; padding: 6px 12px;
  border-left: 4px solid #1F4E5F; background: #F4F7F8; border-radius: 4px; vertical-align: top; }
.vbox .lab { font-size: 0.8em; color: #555; }
.vbox .val { font-size: 1.25em; font-weight: bold; }
.note-box { background: #FFF6DC; border-left: 4px solid #C98A00; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.ok-box { background: #e8f5e9; border-left: 4px solid #2e7d32; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.r-code-box { background-color: #272822; color: #f8f8f2; border-radius: 6px; padding: 12px;
  font-family: 'Consolas', 'Courier New', monospace; font-size: 0.88em; overflow-x: auto; white-space: pre; }
.table { font-size: 0.95em; }
details.r-details { margin: 12px 0; }
details.r-details summary { cursor: pointer; font-weight: 600; color: #1F4E5F; padding: 6px 0; user-select: none; }
details.r-details summary:hover { text-decoration: underline; }
"

# -------------------------------------------------------------------
# POMOCNÉ FUNKCE (formátování)
# -------------------------------------------------------------------
fmt <- function(x, d = 2) {
  unname(ifelse(is.na(x), "NA", formatC(round(x, d) + 0, format = "f", digits = d, decimal.mark = ",")))
}
fmt_p <- function(p) unname(ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0,001", fmt(p, 3))))
# barevné schéma: petrolejová a oranžová (přebíjí téma united)
app_css <- paste0(app_css, "
body { color: #1E2A30; }
.navbar-default { background-color: #1F4E5F !important; border-color: #1F4E5F !important; }
.navbar-default .navbar-brand, .navbar-default .navbar-nav > li > a { color: #fff !important; }
.navbar-default .navbar-nav > .active > a, .navbar-default .navbar-nav > li > a:hover {
  background-color: #163A47 !important; box-shadow: inset 0 -3px 0 #D55E00; }
.navbar-default .navbar-toggle .icon-bar { background-color: #fff; }
h3, h4, a, .nav-tabs > li > a { color: #1F4E5F; }
.well { background-color: #F4F7F8; border-color: #D5E1E5; }
.btn-primary, .btn-primary:hover, .btn-primary:focus, .btn-primary:active {
  background-color: #1F4E5F !important; border-color: #1F4E5F !important; }
.irs-bar, .irs-bar-edge, .irs--shiny .irs-bar, .irs-single, .irs--shiny .irs-single {
  background: #1F4E5F !important; border-color: #1F4E5F !important; }
")

vbox <- function(label, value, col = "#1F4E5F") {
  div(class = "vbox", style = paste0("border-left-color:", col, ";"),
      div(class = "lab", HTML(label)), div(class = "val", value))
}
Vs <- function(s) paste0("<i>V</i><sub>", s, "</sub>")   # V s dolním indexem
r_code_details <- function(txt, label = "Zobrazit R kód výpočtu") {
  tags$details(
    class = "r-details",
    tags$summary(label),
    tags$pre(class = "r-code-box", txt)
  )
}

## ---- Simulace -------------------------------------------------------------
simulate <- function(n, m, nqtl, h2, type, prev, struct, seed) {
  set.seed(seed)
  pop <- rep(0:1, length.out = n)
  chr <- pmin(10L, ceiling(seq_len(m) / max(1, m / 10)))
  p0 <- runif(m, .1, .9)
  dp <- rnorm(m, 0, .2 * struct)
  P <- sapply(seq_len(m), function(j) pmin(pmax(p0[j] + dp[j] * (pop - .5), .02), .98))
  hap <- function() {
    L <- matrix(NA_real_, nrow=n, ncol=m)
    for (cc in unique(chr)) {
      jj <- which(chr == cc)
      block <- matrix(rnorm(n * length(jj)), nrow=n)
      if (length(jj) > 1) for (k in 2:length(jj))
        block[, k] <- .8 * block[, k - 1] + .6 * block[, k]
      L[, jj] <- block
    }
    (L < qnorm(P)) * 1
  }
  Zfull <- hap() + hap()
  colnames(Zfull) <- paste0("SNP_", seq_len(m))
  keep <- apply(Zfull, 2, function(x) is.finite(var(x)) && var(x) > 0)
  Z <- Zfull[, keep, drop=FALSE]
  validate_qtl <- min(nqtl, ncol(Z))
  if (validate_qtl < 1) stop("Simulace nevytvořila žádný variabilní SNP; změňte seed nebo počet jedinců.")
  qtl_names <- sample(colnames(Z), validate_qtl)
  qtl_idx <- match(qtl_names, colnames(Z))
  w <- rnorm(length(qtl_idx))
  raw <- as.vector(Z[, qtl_idx, drop=FALSE] %*% w)
  g <- as.vector(scale(raw))
  sex <- rbinom(n, 1, .5)
  genetic <- sqrt(h2) * g
  residual <- sqrt(1 - h2) * rnorm(n)
  y <- genetic + residual + .3 * sex + 1.5 * struct * pop
  major <- if (type == "bim") 4 * (Z[, qtl_idx[1]] > 0) else numeric(n)
  y <- y + major
  # rozklad rozptylu (u binárního znaku na stupnici skryté náchylnosti)
  parts <- list("QTL (polygenní část)" = genetic, "Major gen" = major,
                "Genetika celkem (skutečná dědivost)" = genetic + major, "Pohlaví" = .3 * sex,
                "Struktura populace" = 1.5 * struct * pop, "Náhodné reziduum" = residual)
  v <- sapply(parts, var)
  vardec <- data.frame("Složka" = names(v), Rozptyl = unname(v), "Podíl v %" = unname(100 * v / var(y)), check.names = FALSE)
  qtl_effect <- sqrt(h2) * w / sd(raw)
  if (type == "bin") y <- as.numeric(y > quantile(y, 1 - prev))
  list(y=y, Z=Z, X=cbind(Intercept=1, Sex=sex), qtl=qtl_idx, vardec=vardec, qtl_effect=qtl_effect,
       major_snp=if (type == "bim") qtl_idx[1] else NA,
       chr=chr[keep], pos=seq_len(ncol(Z)), map_is_synthetic=TRUE,
       map_warning=NULL, missing_rate=rep(0,ncol(Z)), input_missing=0,
       imputed=matrix(FALSE,nrow=nrow(Z),ncol=ncol(Z)), population=pop, sex=sex, h2_setting=h2,
       genetic_component=genetic, residual_component=residual)
}

## ---- Metody ----------------------------------------------------------------
# SMR = jednomarkerová lineární regrese: každý SNP je testován samostatně; výpočet je v aplikaci vektorizovaný.
scan_lm <- function(y, Z, X) {
  y <- as.numeric(y); Z <- as.matrix(Z); X <- as.matrix(X)
  if (nrow(Z) != length(y) || nrow(X) != length(y)) stop("Počet řádků fenotypu, genotypů a kovariát se neshoduje.")
  qx <- qr(X)
  if (qx$rank < ncol(X)) stop("Matice kovariát není plné hodnosti. Zkontrolujte kolineární nebo konstantní kovariáty.")
  Q <- qr.Q(qx)
  yr <- as.vector(y - Q %*% crossprod(Q, y))
  Zr <- Z - Q %*% crossprod(Q, Z)
  sxx <- colSums(Zr^2)
  df <- length(y) - qx$rank - 1L
  beta <- se <- pval <- rep(NA_real_, ncol(Z))
  ok <- is.finite(sxx) & sxx > 1e-10 & df > 0
  beta[ok] <- as.vector(crossprod(Zr[, ok, drop=FALSE], yr)) / sxx[ok]
  rss <- pmax(0, sum(yr^2) - beta[ok]^2 * sxx[ok])
  se[ok] <- sqrt((rss / df) / sxx[ok])
  good <- ok & is.finite(se) & se > 0
  pval[good] <- 2 * pt(-abs(beta[good] / se[good]), df)
  data.frame(beta=beta, se=se, p=pval)
}

# Vrací numericky stabilní transformaci pro GLS; eigenvalues jsou oříznuty kvůli numerickému šumu.
mlm_transform <- function(y, Z, X, K) {
  vc <- rrBLUP::mixed.solve(y=y, K=K, X=X)
  if (!is.finite(vc$Vu) || !is.finite(vc$Ve) || vc$Vu <= 1e-10 || vc$Ve < 0) return(NULL)
  E <- eigen(K, symmetric=TRUE)
  ratio <- as.numeric(vc$Ve / vc$Vu)
  denom <- pmax(E$values, 0) + ratio
  denom[!is.finite(denom) | denom < 1e-10] <- 1e-10
  Tm <- sweep(t(E$vectors), 1, sqrt(denom), "/")
  list(y=as.vector(Tm %*% y), Z=Tm %*% Z, X=Tm %*% X)
}

# MLM s LOCO: pro každý chromozom se K počítá bez markerů testovaného chromozomu.
# Pokud mimo chromozom nezbývají alespoň 2 variabilní SNP, použije se celogenomová K a vrátí se upozornění.
scan_mlm <- function(y, Z, X, chr=NULL) {
  if (!requireNamespace("rrBLUP", quietly=TRUE)) stop("Pro MLM je potřeba balíček rrBLUP.")
  if (is.null(chr) || length(unique(chr)) < 2) {
    K <- rrBLUP::A.mat(Z - 1)
    tr <- mlm_transform(y, Z, X, K)
    if (is.null(tr)) {
      out <- scan_lm(y, Z, X)
      attr(out, "warning") <- "Odhad složek rozptylu byl hraniční; výsledek je fallback na SMR."
      return(out)
    }
    out <- scan_lm(tr$y, tr$Z, tr$X)
    attr(out, "warning") <- "MLM používá celogenomovou matici K; LOCO nebylo možné použít bez mapy s více chromozomy."
    return(out)
  }
  out <- data.frame(beta=rep(NA_real_,ncol(Z)), se=NA_real_, p=NA_real_)
  warnings <- character(0)
  for (cc in unique(chr)) {
    test_idx <- which(chr == cc)
    kin_idx <- which(chr != cc)
    if (length(kin_idx) < 2) {
      kin_idx <- seq_len(ncol(Z))
      warnings <- c(warnings, paste0("Chromozom ",cc,": LOCO nebylo možné, použita celogenomová K."))
    }
    K <- rrBLUP::A.mat(Z[,kin_idx,drop=FALSE] - 1)
    tr <- tryCatch(mlm_transform(y, Z[,test_idx,drop=FALSE], X, K), error=function(e) NULL)
    if (is.null(tr)) {
      warnings <- c(warnings, paste0("Chromozom ",cc,": hraniční odhad variance, použita SMR."))
      out[test_idx,] <- scan_lm(y, Z[,test_idx,drop=FALSE], X)
    } else out[test_idx,] <- scan_lm(tr$y, tr$Z, tr$X)
  }
  if (length(warnings)) attr(out,"warning") <- paste(unique(warnings),collapse=" ")
  out
}
# RR-BLUP: všechny SNP současně, u ~ N(0, I*Vu); bez P-hodnot
scan_rr <- function(y, Z, X) {
  u <- mixed.solve(y = y, Z = Z, X = X)$u
  data.frame(beta = as.vector(u), se = NA, p = NA)
}
# Logistická regrese s explicitní kontrolou obou tříd, hodnosti a separace.
scan_logit <- function(y, Z, X) {
  if (length(unique(y)) != 2) stop("Logistická regrese vyžaduje obě fenotypové třídy (0 i 1).")
  out <- lapply(seq_len(ncol(Z)), function(j) {
    dat <- data.frame(y=y, X[, -1, drop=FALSE], snp=Z[,j], check.names=FALSE)
    fit_warnings <- character(0)
    fit <- tryCatch(withCallingHandlers(glm(y ~ ., data=dat, family=binomial()),
      warning=function(w) { fit_warnings <<- c(fit_warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error=function(e) NULL)
    if (is.null(fit) || !isTRUE(fit$converged) || any(!is.finite(coef(fit))) ||
        any(grepl("fitted probabilities numerically 0 or 1", fit_warnings)) ||
        any(fitted(fit) < 1e-8 | fitted(fit) > 1-1e-8)) return(c(beta=NA,se=NA,p=NA))
    cf <- tryCatch(summary(fit)$coefficients["snp",c(1,2,4)], error=function(e) rep(NA_real_,3))
    if (any(!is.finite(cf))) return(c(beta=NA,se=NA,p=NA))
    setNames(as.numeric(cf),c("beta","se","p"))
  })
  as.data.frame(do.call(rbind,out))
}

# Cochran-Armitage trend test pro genotypové dávky 0/1/2; neadjustuje kovariáty.
scan_trend <- function(y, Z, X, imputed=NULL) {
  if (length(unique(y)) != 2) stop("Test trendu vyžaduje obě fenotypové třídy (0 i 1).")
  if (is.null(imputed)) imputed <- matrix(FALSE,nrow=nrow(Z),ncol=ncol(Z))
  p <- vapply(seq_len(ncol(Z)), function(j) {
    g <- Z[,j]
    observed <- is.finite(g) & !imputed[,j] & abs(g-round(g)) < 1e-8
    g <- g[observed]; yy <- y[observed]
    if (length(g) < 3) return(NA_real_)
    counts <- tabulate(as.integer(g)+1L, nbins=3L)
    cases <- vapply(0:2, function(k) sum(yy[g == k] == 1), numeric(1))
    if (sum(counts > 0) < 2 || sum(cases) == 0 || sum(cases) == sum(counts)) return(NA_real_)
    tryCatch(stats::prop.trend.test(x=cases, n=counts, score=0:2)$p.value,
             error=function(e) NA_real_)
  }, numeric(1))
  data.frame(beta=NA_real_, se=NA_real_, p=p)
}

# Vytvoří plnohodnostní návrhovou matici a informuje o vyřazených sloupcích.
independent_design <- function(X) {
  q <- qr(X)
  keep <- sort(q$pivot[seq_len(q$rank)])
  X[,keep,drop=FALSE]
}
# Krokový vícelokusový model (ilustrace principu, NENÍ to FarmCPU ani BLINK):
# nejsilnější SNP se přidá mezi kovariáty a ostatní se testují znovu
scan_step <- function(y, Z, X, k = 5) {
  sel <- integer(0)
  hist <- data.frame(Krok = 0, SNP = "— (pouze X)", P_v_kroku = NA_real_,
                     BIC = round(BIC(lm(y ~ X - 1)), 1), Rozhodnuti = "Start",
                     stringsAsFactors = FALSE)
  repeat {
    Xs0 <- cbind(X, Z[, sel, drop = FALSE])
    Xs <- independent_design(Xs0)
    r  <- scan_lm(y, Z, Xs)
    bad <- colSums(qr.resid(qr(Xs), Z)^2) < 1e-8    # vybrané a s nimi kolineární SNP
    r$p[bad] <- 1; r$beta[bad] <- 0; r$se[bad] <- NA
    valid <- which(is.finite(r$p))
    if (length(sel) >= k || !length(valid)) break
    j <- valid[which.min(r$p[valid])]
    if (r$p[j] >= .05 / ncol(Z)) break
    sel <- c(sel, j)
    b <- BIC(lm(y ~ cbind(X, Z[, sel, drop = FALSE]) - 1))
    hist <- rbind(hist, data.frame(Krok = length(sel), SNP = colnames(Z)[j],
                                   P_v_kroku = signif(r$p[j], 3),
                                   BIC = round(b, 1), Rozhodnuti = "Přidán do kovariát",
                                   stringsAsFactors = FALSE))
  }
  if (length(sel)) {                                # efekty vybraných SNP ve společném modelu
    Xs <- independent_design(cbind(X, Z[, sel, drop = FALSE]))
    co <- summary(lm(y ~ Xs - 1))$coefficients
    co <- co[nrow(co) - length(sel) + seq_along(sel), , drop = FALSE]
    r[sel, c("beta", "se", "p")] <- co[, c(1, 2, 4)]
  }
  attr(r, "sel") <- colnames(Z)[sel]
  attr(r, "history") <- hist
  r
}


# Výukový BLINK: LD filtr (r2 > 0,7) + výběr kofaktorů podle BIC + záznam historie
scan_blink_edu <- function(y, Z, X, max_k = 10, r2_cut = 0.7) {
  base <- scan_lm(y, Z, X)
  # Kandidáti jsou předfiltrováni pevnou Bonferroni hranicí 0,05/m; není to uživatelská korekce výsledného GWAS.
  cand <- which(is.finite(base$p) & base$p < 0.05 / ncol(Z))
  cand <- cand[order(base$p[cand])]

  sel <- integer(0)
  best_bic <- BIC(lm(y ~ X - 1))
  hist <- data.frame(Krok = 0, SNP = "— (pouze X)", P_v_kroku = NA_real_,
                     BIC = round(best_bic, 1), Rozhodnuti = "Start",
                     stringsAsFactors = FALSE)

  for (j in cand) {
    if (length(sel) >= max_k) break
    if (length(sel) && max(cor(Z[, j], Z[, sel])^2) > r2_cut) {
      hist <- rbind(hist, data.frame(Krok = nrow(hist), SNP = colnames(Z)[j],
                                     P_v_kroku = signif(base$p[j], 3),
                                     BIC = NA_real_,
                                     Rozhodnuti = paste0("Přeskočen (LD r² > ", r2_cut, ")"),
                                     stringsAsFactors = FALSE))
      next
    }
    Xcandidate <- cbind(X, Z[, c(sel, j), drop = FALSE])
    if (qr(Xcandidate)$rank < qr(cbind(X, Z[,sel,drop=FALSE]))$rank + 1L) {
      hist <- rbind(hist, data.frame(Krok=nrow(hist), SNP=colnames(Z)[j], P_v_kroku=signif(base$p[j],3),
                                     BIC=NA_real_, Rozhodnuti="Přeskočen (kolineární s modelem)", stringsAsFactors=FALSE))
      next
    }
    Xs <- independent_design(Xcandidate)
    b <- BIC(lm(y ~ Xs - 1))
    if (b < best_bic) {
      sel <- c(sel, j); best_bic <- b
      hist <- rbind(hist, data.frame(Krok = nrow(hist), SNP = colnames(Z)[j],
                                     P_v_kroku = signif(base$p[j], 3),
                                     BIC = round(b, 1),
                                     Rozhodnuti = "Přijat (zlepšil BIC)",
                                     stringsAsFactors = FALSE))
    } else {
      hist <- rbind(hist, data.frame(Krok = nrow(hist), SNP = colnames(Z)[j],
                                     P_v_kroku = signif(base$p[j], 3),
                                     BIC = round(b, 1),
                                     Rozhodnuti = "Zamítnut (nezlepšil BIC)",
                                     stringsAsFactors = FALSE))
    }
  }
  Xs <- independent_design(cbind(X, Z[, sel, drop = FALSE]))
  r <- scan_lm(y, Z, Xs)
  if (length(sel)) {
    co <- summary(lm(y ~ Xs - 1))$coefficients
    co <- co[nrow(co) - length(sel) + seq_along(sel), , drop = FALSE]
    r[sel, c("beta", "se", "p")] <- co[, c(1, 2, 4)]
  }
  attr(r, "sel") <- colnames(Z)[sel]
  attr(r, "history") <- hist
  r
}

# Ukázka skutečného FarmCPU a BLINK pro samostatnou práci (aplikace tyto algoritmy nespouští).
farm_code <- r"---(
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
)---"

methods <- list(
  quant = c("SMR – jednomarkerová lineární regrese" = "lm",
            "MLM (smíšený model)" = "mlm",
            "RR-BLUP" = "rr",
            "Výukový krokový vícelokusový model" = "step",
            "Výuková aproximace inspirovaná BLINK" = "blink_edu"),
  bin = c("Logistická regrese" = "logit",
          "Cochran-Armitageův test trendu (neadjustovaný)" = "trend"))
funs <- list(step = scan_step, blink_edu = scan_blink_edu,
             lm = scan_lm, mlm = scan_mlm, rr = scan_rr, logit = scan_logit, trend = scan_trend)

## ---- Texty -----------------------------------------------------------------
intro <- r"---(
<h4>GWAS začíná biologickou otázkou</h4>
<p>Představte si, že chceme zjistit, které genetické varianty souvisejí s odolností včel vůči kleštíkovi Varroa, s užitkovostí skotu nebo s náchylností ke konkrétnímu onemocnění. GWAS porovnává fenotypy a genotypy mnoha jedinců a hledá SNP, jejichž genotyp statisticky souvisí se sledovaným znakem.</p>
<p><b>Každý bod ve výsledku představuje jeden SNP.</b> Asociace neznamená, že SNP je příčinou znaku. Může pouze ležet v LD s příčinnou variantou (QTL). Výsledek je proto kandidátní oblast, kterou je nutné biologicky ověřit.</p>
<h4>Co musí být v datech?</h4>
<ul><li>Fenotyp každého jedince (spojitý nebo 0/1).</li><li>Genotypy SNP kódované 0, 1, 2 jako počet kopií sledované alely.</li><li>Identifikátor jedince a případné kovariáty (např. pohlaví, věk, skupina).</li><li>U reálných dat také kvalitní mapa SNP s chromozomem a fyzickou pozicí.</li></ul>
<h4>Jak číst výsledky?</h4>
<p>Nejdříve ověřte kvalitu dat, potom zvolte model, prohlédněte Manhattan a QQ plot, zkontrolujte nejsilnější SNP a teprve poté formulujte biologickou interpretaci. P-hodnota měří statistickou evidenci proti nulové hypotéze; neříká velikost biologického účinku ani pravděpodobnost, že je hypotéza pravdivá.</p>
<h4>Typy znaků</h4>
<table class="table"><tr><th>Znak</th><th>Příklad</th><th>Model v aplikaci</th></tr>
<tr><td>Kvantitativní</td><td>hmotnost, výška, užitkovost</td><td>SMR – jednomarkerová lineární regrese; MLM; RR-BLUP</td></tr>
<tr><td>Binární</td><td>nemocný / zdravý</td><td>logistická regrese; neadjustovaný Cochran-Armitageův test trendu. Lineární MLM pro binární znak není podporován.</td></tr>
<tr><td>Bimodální spojitý</td><td>major gen nebo směs dvou linií</td><td>zachovat spojitý fenotyp a vysvětlit zdroj dvou skupin</td></tr></table>
<p><b>Důležité:</b> aplikace je výukový model. Některé metody jsou zjednodušené ilustrace principu a simulovaná mapa není skutečná genomová mapa. Kontrola MAF a chybějících dat je implementována; HWE je v této verzi pouze vysvětleno jako doporučený krok, nikoli použito jako automatický filtr.</p>)---"

formulas <- r"---(
<h4>Vzorce</h4>
SMR (jednomarkerová lineární regrese): $$y = Xb + x_j\beta_j + e,\quad \hat\beta_j=\frac{\tilde x_j'\tilde y}{\tilde x_j'\tilde x_j},\quad t=\frac{\hat\beta_j}{SE(\hat\beta_j)}$$
(vlnovka = hodnoty očištěné o fixní efekty)
<br>MLM: $$y = Xb + x_j\beta_j + g + e,\quad g\sim N(0,K\sigma^2_g),\quad e\sim N(0,I\sigma^2_e)$$
$$K=\frac{WW'}{2\sum p_k(1-p_k)},\qquad h^2_g=\frac{\sigma^2_g}{\sigma^2_g+\sigma^2_e}$$
Vícelokusový model (didaktická ilustrace): $$y = Xb + \sum_{k=1}^{K} q_k\gamma_k + x_j\beta_j + e$$
$$\mathrm{BIC} = -2\ln(L) + k\ln(n)$$
RR-BLUP: $$y=Xb+Zu+e,\quad \hat u = (Z'MZ+\lambda I)^{-1}Z'My,\quad \lambda=\sigma^2_e/\sigma^2_u,\quad GEBV=Z\hat u$$
(M odstraňuje fixní efekty)
<br>Logistická regrese: $$\ln\frac{P(y=1)}{1-P(y=1)}=Xb+x_j\beta_j,\qquad OR=e^{\beta_j}$$
Test trendu: $$\chi^2_1=\frac{\left[\sum_{i=0}^{2}s_i\,(r_i-n_i\hat p)\right]^2}{\hat p(1-\hat p)\left[\sum n_is_i^2-\frac{(\sum n_is_i)^2}{N}\right]}=N\,r^2_{xy}$$<p>s<sub>i</sub> = 0, 1, 2 (počet alel), n<sub>i</sub> = počet jedinců s genotypem i, r<sub>i</sub> = z toho případů, N = celkový počet, p̂ = podíl případů v souboru, r<sub>xy</sub> = korelace dávky a fenotypu 0/1.</p>
Mnohonásobné testování: $$\alpha_{Bonf}=\alpha/m,\qquad \lambda_{GC}=\frac{\mathrm{median}(\chi^2)}{0.455})---"
formulas <- paste0(formulas, "$$")

student <- r"---(# GWAS krok za krokem: SMR (jednomarkerová lineární regrese) a MLM
# Soubor: snp_data_sablona.xlsx (nebo vlastní soubor stejné struktury)
# install.packages(c("readxl", "rrBLUP"))
library(readxl)
library(rrBLUP)

file <- "snp_data_sablona.xlsx"
d <- as.data.frame(read_excel(file, sheet="data"))
stopifnot(all(c("Animal_ID", "Phenotype", "Sex", "Age") %in% names(d)))
stopifnot(!anyDuplicated(d$Animal_ID), all(!is.na(d$Animal_ID)))
d <- d[complete.cases(d[, c("Phenotype", "Sex", "Age")]), , drop=FALSE]
snp <- grep("^SNP_", names(d), value=TRUE)
stopifnot(length(snp) > 0)
for (nm in snp) {
  original <- d[[nm]]
  numeric_value <- suppressWarnings(as.numeric(as.character(original)))
  invalid <- !is.na(original) & trimws(as.character(original)) != "" & is.na(numeric_value)
  stopifnot(!any(invalid))
  d[[nm]] <- numeric_value
}
Z0 <- as.matrix(d[, snp, drop=FALSE])
stopifnot(all(is.na(Z0) | (is.finite(Z0) & Z0 %in% 0:2)))
missing_rate <- colMeans(is.na(Z0))
Z0 <- Z0[, missing_rate <= 0.10, drop=FALSE]
missing_rate <- missing_rate[missing_rate <= 0.10]
stopifnot(ncol(Z0) > 0)
for (j in seq_len(ncol(Z0))) {
  stopifnot(any(is.finite(Z0[,j])))
  Z0[is.na(Z0[,j]),j] <- mean(Z0[,j], na.rm=TRUE)
}
keep <- apply(Z0, 2, function(x) is.finite(var(x)) && var(x) > 0)
Z <- Z0[,keep,drop=FALSE]
stopifnot(ncol(Z) > 0)
y <- as.numeric(d$Phenotype)
X <- model.matrix(~ factor(Sex) + Age, data=d)
stopifnot(qr(X)$rank == ncol(X), nrow(X) > ncol(X)+2)

# 1) SMR: každý SNP je testován samostatně lineární regresí.
# Beta udává změnu fenotypu na jednu kopii alely kódované dávkou 0/1/2.
smr <- lapply(seq_len(ncol(Z)), function(j) {
  fit <- lm(y ~ X + Z[,j] - 1)
  cf <- summary(fit)$coefficients
  data.frame(SNP=colnames(Z)[j], beta=cf[nrow(cf),1], se=cf[nrow(cf),2], p=cf[nrow(cf),4])
})
smr <- do.call(rbind, smr)

# 2) MLM s LOCO, pokud je dostupná mapa s více chromozomy.
map_sheets <- excel_sheets(file)
if ("map" %in% tolower(map_sheets)) {
  map <- as.data.frame(read_excel(file, sheet=map_sheets[match("map",tolower(map_sheets))]))
  stopifnot(all(c("SNP","Chromosome","Position") %in% names(map)))
  stopifnot(!anyDuplicated(map$SNP), all(colnames(Z) %in% map$SNP))
  map <- map[match(colnames(Z),map$SNP),]
  stopifnot(all(is.finite(as.numeric(map$Position))), all(as.numeric(map$Position)>0))
  chr <- as.character(map$Chromosome)
} else {
  warning("Chybí mapovací list; MLM použije celogenomovou matici K bez LOCO.")
  chr <- rep("all", ncol(Z))
}
mlm <- data.frame(SNP=colnames(Z), beta=NA_real_, se=NA_real_, p=NA_real_)
for (cc in unique(chr)) {
  test <- which(chr==cc); kin <- which(chr!=cc)
  if (length(kin)<2) kin <- seq_len(ncol(Z))
  K <- A.mat(Z[,kin,drop=FALSE]-1)
  vc <- mixed.solve(y, K=K, X=X)
  if (!is.finite(vc$Vu) || vc$Vu<=1e-10 || !is.finite(vc$Ve)) {
    warning("Hraniční odhad variance pro chromozom ",cc,"; pro tuto skupinu markerů se použije SMR.")
    mlm[test,2:4] <- smr[match(mlm$SNP[test],smr$SNP),2:4]
  } else {
    E <- eigen(K,symmetric=TRUE)
    den <- pmax(E$values,0)+as.numeric(vc$Ve/vc$Vu)
    den[!is.finite(den)|den<1e-10] <- 1e-10
    Tm <- sweep(t(E$vectors),1,sqrt(den),"/")
    yt <- as.vector(Tm%*%y); Xt <- Tm%*%X; Zt <- Tm%*%Z[,test,drop=FALSE]
    for (k in seq_along(test)) {
      cf <- summary(lm(yt ~ Xt + Zt[,k] - 1))$coefficients
      mlm[test[k],2:4] <- cf[nrow(cf),1:4][c(1,2,4)]
    }
  }
}

# 3) Korekce mnohonásobného testování a přehled výsledků.
smr$FDR_BH <- p.adjust(smr$p, method="BH")
mlm$FDR_BH <- p.adjust(mlm$p, method="BH")
print(head(smr[order(smr$p),],10))
print(head(mlm[order(mlm$p),],10))
# Poznámka: RR-BLUP je predikční model a neposkytuje přímo asociační P-hodnoty.
)---"

## ---- UI --------------------------------------------------------------------
intro_parts <- strsplit(intro, "<h4>Typy znaků</h4>", fixed = TRUE)[[1]]
intro_principle <- intro_parts[1]
intro_types <- paste0("<h4>Typy znaků</h4>", intro_parts[2])
page <- function(...) fluidRow(column(10, offset = 1, ...))
note <- function(...) div(class = "note-box", HTML(paste0(...)))
ui <- navbarPage(
  theme = app_theme, title = "QG 5: GWAS - asociační analýza",
  header = tagList(tags$head(tags$style(HTML(app_css)), tags$script(HTML(logo_js))), withMathJax()),
  footer = div(class = "text-muted", style = "text-align:center; padding:12px; margin-top:20px; border-top:1px solid #ddd; font-size:0.9em;",
    HTML(paste0("Autor: <b>Tomáš Urban</b>, UMFGZ, AF MENDELU © ", format(Sys.Date(), "%Y"), " (verze ", app_version, ") | ")),
    actionLink("cite", "Jak citovat tuto aplikaci", icon = icon("quote-right"), style = "font-weight:bold;")),
  tabPanel("Úvod", page(
    h3("Celogenomová asociační analýza (GWAS)"),
    p("Aplikace doprovází cvičení 11. Ukazuje, co GWAS je, pro které znaky se hodí a jak se jednotlivé metody počítají."),
    div(class = "formula-box", HTML("<b>Model jednoho SNP:</b> <b>y</b> = <b>Xb</b> + <b>x</b><sub>j</sub>β<sub>j</sub> + <b>e</b><br><b>Smíšený model:</b> <b>y</b> = <b>Xb</b> + <b>x</b><sub>j</sub>β<sub>j</sub> + <b>g</b> + <b>e</b>, &nbsp; var(<b>g</b>) = <b>K</b>σ²<sub>g</sub><br><b>Vícelokusový model:</b> <b>y</b> = <b>Xb</b> + <b>M</b><sub>pseudo</sub><b>γ</b> + <b>x</b><sub>j</sub>β<sub>j</sub> + <b>e</b><br><b>Bonferroniho práh:</b> α/m")),
    h4("Obsah záložek"),
    tags$ol(tags$li(tags$b("Co je GWAS:"), " biologická otázka, data, typy znaků a slovníček."),
      tags$li(tags$b("Experiment:"), " příklady, simulace nebo vlastní data, srovnání s SMR a grafy."),
      tags$li(tags$b("Výpočet:"), " ruční ilustrace SMR, výsledek zvolené metody, historie výběru kofaktorů a R kód."),
      tags$li(tags$b("Přehled:"), " vzorce, skript pro rMVP a úkoly.")),
    note("<b>Jak s aplikací pracovat:</b> v záložce 2 zvolte simulaci nebo vlastní XLSX, nastavte typ znaku a metodu, stiskněte „Spustit analýzu“. U vícelokusových modelů lze zobrazit referenční jednomarkerovou lineární regresi SMR."))),
  tabPanel("1. Co je GWAS", tabsetPanel(
    tabPanel("1A. Princip", br(), page(HTML(intro_principle),
      h4("Princip GWAS v obrázku"),
      plotOutput("principle", height = "560px"),
      div(class = "note-box", HTML("Oranžově je po celou dobu tentýž SNP. <b>1.</b> Každý jedinec má u SNP genotyp 0, 1 nebo 2. <b>2.</b> Porovnáme fenotyp mezi genotypy. <b>3.</b> Test zopakujeme pro každý SNP. <b>4.</b> Každý test je jeden bod Manhattan plotu. Obrázek je schematický.")))),
    tabPanel("1B. Znaky a metody", br(), page(HTML(intro_types))),
    tabPanel("1C. Slovníček", br(), page(tags$dl(
        tags$dt("SNP"), tags$dd("záměna jedné báze; genotyp kódujeme 0, 1, 2 jako počet kopií alely."),
        tags$dt("QTL"), tags$dd("místo v genomu, které ovlivňuje kvantitativní znak."),
        tags$dt("LD (vazbová nerovnováha)"), tags$dd("alely blízkých míst se dědí společně, proto svítí i sousední SNP."),
        tags$dt("Dědivost h²"), tags$dd("podíl fenotypové proměnlivosti daný genetickými rozdíly."),
        tags$dt("P-hodnota"), tags$dd("pravděpodobnost stejně silné nebo silnější asociace, pokud SNP žádný efekt nemá."),
        tags$dt("λ (inflační faktor)"), tags$dd("poměr pozorovaného a očekávaného mediánu testové statistiky; ideálně kolem 1."),
        tags$dt("Matice K"), tags$dd("genomická příbuznost jedinců spočítaná ze SNP. Pokud K obsahuje i právě testovaný marker, může vznikat proximal contamination; pro robustní reálné GWAS se používá např. LOCO přístup."),
        tags$dt("REML"), tags$dd("metoda odhadu složek rozptylu."),
        tags$dt("BIC"), tags$dd("kritérium, které porovnává modely a penalizuje počet parametrů; menší je lepší."),
        tags$dt("Pseudo-QTN"), tags$dd("vybraný SNP zařazený do modelu jako kovariáta."),
        tags$dt("MAF"), tags$dd("frekvence méně časté alely. U vzácných alel je síla testu malá."),
        tags$dt("HWE (Hardyho–Weinbergova rovnováha)"), tags$dd("očekávané četnosti genotypů při dané frekvenci alel. Velká odchylka může ukazovat na chybu genotypování, ale i na selekci nebo strukturu populace."),
        tags$dt("Imputace"), tags$dd("doplnění chybějícího genotypu odhadem. Jednoduchá varianta použije průměr SNP."),
        tags$dt("LOCO (leave one chromosome out)"), tags$dd("matice K se počítá bez chromozomu, na kterém leží testovaný SNP, aby efekt SNP nepohltila příbuznost."),
        tags$dt("FDR"), tags$dd("očekávaný podíl falešných nálezů mezi všemi označenými jako významné."),
        tags$dt("OR (poměr šancí)"), tags$dd("kolikrát se změní šance onemocnění s každou další kopií alely. 1 znamená žádný efekt."),
        tags$dt("GEBV"), tags$dd("genomicky odhadnutá plemenná hodnota: součet odhadnutých efektů SNP jedince."),
        tags$dt("Síla testu"), tags$dd("pravděpodobnost, že skutečný efekt odhalíme. Roste s počtem jedinců a velikostí efektu.")))))),
  tabPanel("2. Experiment", sidebarLayout(
    sidebarPanel(width = 4,
      radioButtons("mode", "Režim", c("Základní" = "basic", "Pokročilý" = "adv"), inline = TRUE),
      conditionalPanel("input.mode == 'basic'", helpText("Kvantitativní a bimodální znaky, metody SMR a MLM. Binární znak, další metody a vlastní data jsou v pokročilém režimu.")),
      selectInput("preset", "Příklad:", c("Kvantitativní znak, několik QTL" = "q", "Polygenní znak" = "poly",
        "Struktura populace" = "str", "Binární znak" = "bin", "Bimodální znak" = "bim")),
      selectInput("type", "Typ znaku", c("Kvantitativní" = "quant", "Binární (0/1)" = "bin", "Bimodální (major gen)" = "bim")),
      selectInput("method", "Metoda", methods$quant),
      helpText("SMR = jednomarkerová lineární regrese s kontrolou kovariát. MLM navíc modeluje genomickou příbuznost (LOCO při vícechromozomové mapě). RR-BLUP odhaduje efekty pro predikci, nikoli P-hodnoty. Cochran-Armitageův test trendu je neadjustovaný."),
      conditionalPanel("input.method=='step'",
        sliderInput("k", "Max. počet SNP v kovariátách (0 = SMR)", 0, 10, 0),
        helpText("Přidávejte po jednom a po každé změně spusťte analýzu. Model nepoužívá matici příbuznosti.")),
      conditionalPanel("input.method=='blink_edu'",
        sliderInput("k_blink", "Max. počet kofaktorů (BLINK)", 1, 10, 8),
        sliderInput("r2_cut", "LD filtr (maximální r²)", 0.2, 0.95, 0.7, 0.05),
        helpText("Výuková aproximace: filtruje SNP v LD a vybírá kofaktory pomocí BIC. Není to plná implementace BLINK.")),
      conditionalPanel("input.mode == 'adv'",
        conditionalPanel("input.method != 'lm' && input.method != 'rr' && input.type != 'bin'",
        checkboxInput("compare_smr", "Porovnat s referenční jednomarkerovou lineární regresí (SMR)", FALSE))),
      sliderInput("n", "Počet jedinců", 100, 1000, 400, 100),
      helpText("Více jedinců obvykle zvyšuje sílu testu, ale také výpočetní náročnost."),
      sliderInput("nqtl", "Počet simulovaných QTL", 1, 50, 5),
      helpText("Při stejném celkovém genetickém příspěvku vede více QTL zpravidla k menším účinkům jednotlivých lokusů."),
      sliderInput("h2", "Nastavená dědivost h² (simulace)", .05, .9, .5, .05),
      helpText("Jde o nastavení genetické složky před přidáním pohlaví a populační struktury, nikoli záruku stejné realizované heritability konečného fenotypu."),
      conditionalPanel("input.type=='bin'", sliderInput("prev", "Podíl případů", .05, .5, .3, .05)),
      sliderInput("struct", "Struktura populace", 0, 1, 0, .1),
      helpText("Vyšší hodnota zvyšuje rozdíly ve frekvencích alel a fenotypu mezi dvěma simulovanými skupinami; může vytvářet falešné asociace."),
      radioButtons("corr", "Korekce (α = 0,05)", c("Bonferroni" = "bonferroni", "FDR (BH)" = "BH", "Žádná" = "none")),
      conditionalPanel("input.mode == 'adv'",
        radioButtons("data_source", "Zdroj dat", c("Simulace"="sim", "Vlastní XLSX"="file"), selected="sim", inline=TRUE),
      conditionalPanel("input.data_source == 'sim'",
        sliderInput("m", "Počet SNP", 200, 2000, 1000, 200),
        numericInput("seed", "Číslo simulace", 1)),
      conditionalPanel("input.data_source == 'file'",
        fileInput("file", "Vlastní data (XLSX)", accept = ".xlsx"),
        helpText("List data: Animal_ID, Phenotype, Sex, Age a SNP_1...; genotypy 0/1/2. Volitelný list map: SNP, Chromosome, Position. Animal_ID musí být jedinečné."))),
      actionButton("go", "Spustit analýzu", class = "btn-primary")),
    mainPanel(width = 8,
      uiOutput("stale"),
      uiOutput("summary"),
      actionButton("save_run", "Uložit výsledek k porovnání"),
      actionButton("clear_runs", "Smazat uložené"),
      tableOutput("runs"),
      conditionalPanel("input.go == 0", div(class="note-box", "Zvolte scénář a stiskněte Spustit analýzu. Výsledky se zobrazí zde.")),
      tableOutput("corrtab"),
      helpText("Korekce nemění P-hodnoty ani výšku bodů, jen práh, od kterého SNP považujeme za významný."),
      h4("1. Jak vypadají fenotypová data?"),
      plotOutput("hist", height = "230px"),
      h4("2. Které SNP vykazují asociaci?"),
      plotOutput("manhattan", height = "380px"),
      div(class = "note-box", HTML("<b>Schematický Manhattan plot:</b> každý bod je jeden SNP, čím výš, tím menší P-hodnota. V simulaci fialové čáry označují známé vložené QTL; u vlastních dat nejsou k dispozici. Osa X je pouze pořadí SNP, pokud nebyla načtena skutečná mapa.")),
      plotOutput("qq", height = "320px"),
      div(class = "note-box", HTML("<b>QQ plot:</b> porovnává očekávané a pozorované P-hodnoty. Odklon v pravém konci může odpovídat skutečným asociacím; posun celé distribuce může ukazovat inflaci, ale také polygenitu či chybnou specifikaci modelu.")),
      conditionalPanel("input.mode == 'adv'",
        uiOutput("simcode")),
      h4("3. Nejsilnější výsledky"), tableOutput("top"),
      h4("Skutečné QTL: co metoda našla a co ne"),
      helpText("Jen u simulovaných dat. Hledejte, zda unikají hlavně QTL s malým efektem nebo nízkou MAF. „Přes souseda“ znamená významný SNP nejvýše 3 pozice od QTL."),
      tableOutput("qtltab"),
      conditionalPanel("input.mode == 'adv'",
        h4("Z čeho se skládá variabilita fenotypu"),
      helpText("Posuvník h² nastavuje poměr mezi QTL a reziduem. Skutečný podíl genetiky se liší, protože se přidává pohlaví, struktura populace a major gen. Podíly nemusí dát přesně 100 % (složky spolu mohou korelovat). U binárního znaku jde o skrytou náchylnost."),
      tableOutput("vardec"),
      h4("Kontrola kvality a omezení"), uiOutput("data_note"), tableOutput("qc_table"))))),
  tabPanel("3. Výpočet krok za krokem", page(
    p("Nejprve spusťte analýzu v záložce 2. Pokud jste ji ještě nespustili, vyberte scénář a stiskněte tlačítko Spustit analýzu."),
    uiOutput("ml_panel"),
    selectInput("snp", "Detail vybraného SNP (seřazeno od nejsilnějšího):", NULL),
    plotOutput("geno", height = "300px"),
    uiOutput("geno_note"),
    verbatimTextOutput("steps"),
    uiOutput("code"),
    h4("Kompletní skript pro samostatnou práci"),
    p("Spustíte ho v R mimo aplikaci; soubor snp_data_sablona.xlsx (nebo vlastní soubor stejné struktury) musí být v pracovní složce."),
    downloadButton("dl", "Stáhnout R skript"),
    downloadButton("template", "Stáhnout šablonu dat (XLSX)"),
    tags$details(class = "r-details", tags$summary("Zobrazit skript"), tags$pre(class = "r-code-box", student)))),
  tabPanel("4. Přehled", tabsetPanel(
    tabPanel("4A. Vzorce", br(), page(div(class = "formula-box", HTML(formulas)))),
    tabPanel("4B. FarmCPU a BLINK", br(), page(
      p("Vícelokusové modely zařazují nejsilnější SNP (pseudo-QTN) jako kovariáty:"),
      div(class = "formula-box", withMathJax("$$y = Xb + \\sum_k q_k\\gamma_k + x_j\\beta_j + e$$")),
      p("FarmCPU je v přiloženém samostatném skriptu spouštěn skutečnou implementací rMVP::MVP(method = \"FarmCPU\"). BLINK je samostatně spouštěn implementací GAPIT (model = \"Blink\"); rMVP 1.4.6 parametr BLINK nepodporuje. Výuková aproximace BLINK dostupná v této aplikaci (LD filtr + výběr kofaktorů) není plnohodnotnou implementací původního algoritmu. Pro reálnou analýzu použijte skutečnou mapu SNP a ověřte kvalitu dat i výstupy obou programů. Binární fenotyp v tomto skriptu není určen pro tyto dvě kvantitativní analýzy."),
      h4("R skript: FarmCPU přes rMVP a BLINK přes GAPIT"), p("Skript spouští dvě samostatné skutečné analýzy. FarmCPU používá rMVP a big.matrix; BLINK používá GAPIT a jeho model Blink. Je nutné připojení k internetu při prvním načtení funkcí GAPIT. List 'map' musí obsahovat sloupce SNP, Chromosome a Position."), downloadButton("dl_farm_blink", "Stáhnout skript FarmCPU + BLINK"), tags$pre(class = "r-code-box", farm_code))),
    tabPanel("4C. Úkoly", br(), page(
      div(class = "note-box", "Pro úkoly s binárním znakem, vícelokusovými metodami nebo BLINKem přepněte v záložce 2 na Pokročilý režim."),tags$ol(
      tags$li("Nastavte 3 QTL a potom 50 QTL při stejné h². Kolik jich najdete a proč?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Při stejném h² se s rostoucím počtem QTL zmenšuje průměrný podíl genetické variance připadající na jeden lokus. Jednotlivé efekty jsou proto hůře zjistitelné a část QTL zůstane pod zvoleným prahem. Počet nalezených QTL závisí také na velikosti souboru, MAF a korekci na vícenásobné testování.")),
      tags$li("Zvyšte strukturu populace na 1. Porovnejte λ a falešné nálezy u SMR a MLM.",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Při silnější populační struktuře může jednomarkerová regrese (SMR) vykazovat inflaci testových statistik (λ) a více falešných asociací, pokud se alelové frekvence i fenotyp liší mezi skupinami. MLM využívá matici příbuznosti K a může tuto inflaci zmírnit. Není to však automatické: záleží na datech, konstrukci K a na tom, jak dobře model zachycuje strukturu.")),
      tags$li("Měňte počet jedinců ze 100 na 1000. Jak se mění síla testu?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "S větším počtem jedinců se obvykle zmenšuje nejistota odhadu efektu a roste statistická síla. Více skutečných QTL tak může překročit zvolený práh. Nárůst síly ale není stejný pro všechny lokusy – závisí také na velikosti efektu, MAF, fenotypové variabilitě a korekci na vícenásobné testování.")),
      tags$li("Porovnejte Bonferroni, FDR a žádnou korekci.",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Bonferroni kontroluje pravděpodobnost alespoň jednoho falešně pozitivního nálezu v celé sadě testů (FWER), a proto bývá nejpřísnější. Benjaminiho–Hochbergova metoda (BH) kontroluje očekávaný podíl falešných nálezů mezi označenými asociacemi (FDR) a obvykle poskytne více nálezů. Bez korekce bývá falešně pozitivních výsledků více. Konkrétní počty závisí na datech.")),
      tags$li("U bimodálního znaku najděte major gen. Co se stane s menšími QTL?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Major gen s velkým efektem může vysvětlovat podstatnou část rozdílů mezi jedinci a překrýt signál menších QTL. Po zahrnutí major lokusu jako kovariáty se mohou některé menší efekty lépe projevit. Záleží však na jejich velikosti, vazebné nerovnováze a na tom, zda je major lokus správně identifikován.")),
      tags$li("U binárního znaku snižte podíl případů na 0,05. Co se stane se silou testu?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Při prevalenci 0,05 tvoří případy jen malou část souboru. Počet informativních pozorování je nižší, odhady jsou méně přesné a statistická síla obvykle klesá. U logistických modelů se navíc mohou objevit problémy s řídkými kategoriemi nebo separací.")),
      tags$li(tags$b("Efekt stínění:"), " Vyberte „Kvantitativní znak, několik QTL“, zvolte vícelokusový model po krocích s k = 0 (SMR) a pak postupně zvyšujte k z 0 na 1, 2 a 5. Sledujte, jak se mění asociace sousedních markerů v LD kolem hlavního QTL.",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Po zařazení hlavního SNP jako kovariáty se může asociace markerů, které jsou s ním v LD, výrazně oslabit. Model tak část společného signálu přisoudí vybranému SNP. Samotné LD tím ale nezaniká; mění se podmíněná asociace markerů. Velikost efektu závisí na síle LD a simulovaných datech.")),
      tags$li(tags$b("SMR vs. MLM vs. výuková aproximace BLINK:"), " Nastavte „Struktura populace“ na 1 a porovnejte λ u SMR, MLM a výukové aproximace BLINK. Proč samotné přidání kofaktorů bez matice příbuznosti nemusí vždy stačit na silnou rodokmenovou strukturu?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "SMR testuje každý marker samostatně bez explicitního modelování příbuznosti. MLM zahrnuje matici K, která zachycuje genetickou podobnost jedinců. Kofaktory mohou zachytit některé hlavní osy populační struktury, ale nemusí dostatečně popsat složitou nebo rodokmenovou příbuznost. BLINK v této aplikaci představuje pouze výukovou aproximaci, nikoli původní algoritmus BLINK.")),
      tags$li(tags$b("LD filtr v aproximaci BLINK:"), " Spusťte výukovou aproximaci, přejděte na záložku 3 a zkontrolujte historii výběru. Které SNP byly přeskočeny kvůli vysokému LD?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Přeskočené SNP jsou silně korelované s již vybraným markerem a přinášejí tedy podobnou informaci. Filtr omezuje redundantní kandidáty. Jde o zjednodušený výukový postup; jeho chování ani výběr markerů nelze považovat za plnou implementaci algoritmu BLINK.")),
      tags$li(tags$b("Asociace není kauzalita:"), " Vyberte nejsilnější SNP. Jaké další informace potřebujete, abyste mohli tvrdit, že varianta biologicky ovlivňuje znak?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "Silná asociace sama o sobě nedokazuje příčinný účinek. Je třeba posoudit LD a možné kauzální varianty, populační strukturu a příbuznost, funkční anotaci, replikaci v nezávislém souboru a podle možností také funkční experiment. Asociovaný SNP může pouze označovat jinou, skutečně funkční variantu.")),
      tags$li(tags$b("MAF a kvalita dat:"), " Porovnejte SNP s nízkou a vysokou MAF. Proč mohou vzácné varianty poskytovat méně spolehlivé odhady?",
        tags$details(class = "r-details", tags$summary("Co jste měli vidět"),
          "U nízké MAF nese minoritní alelu jen malá část jedinců. Odhad efektu proto vychází z menšího počtu nositelů, má větší směrodatnou chybu a test mívá nižší sílu. Výsledek mohou navíc výrazně ovlivnit jednotliví jedinci nebo chyby genotypování. MAF vyjadřuje frekvenci méně časté alely, nikoli nutně frekvenci alely kódované jako 1."))
    )))))
)

## ---- Server ----------------------------------------------------------------
server <- function(input, output, session) {
  observeEvent(input$preset, {
    v <- list(q = list("quant", 5, .5, 0), poly = list("quant", 50, .5, 0), str = list("quant", 5, .5, 1),
              bin = list("bin", 5, .6, 0), bim = list("bim", 5, .5, 0))[[input$preset]]
    updateSelectInput(session, "type", selected = v[[1]])
    updateSliderInput(session, "nqtl", value = v[[2]])
    updateSliderInput(session, "h2", value = v[[3]])
    updateSliderInput(session, "struct", value = v[[4]])
  })
  observeEvent(input$cite, showModal(modalDialog(
    title = "Jak citovat tuto aplikaci", easyClose = TRUE, footer = modalButton("Zavřít"),
    p(paste0("Urban, T. (", format(Sys.Date(), "%Y"), "). QG 4: GWAS - asociační analýza (verze ", app_version,
             ") [Interaktivní webová aplikace]. Mendelova univerzita v Brně. [https://tgu-gen.github.io/QG5]")))))
  # režim: nabídka znaků, příkladů a metod
  observeEvent(input$mode, {
    basic <- input$mode == "basic"
    types <- c("Kvantitativní" = "quant", "Binární (0/1)" = "bin", "Bimodální (major gen)" = "bim")
    presets <- c("Kvantitativní znak, několik QTL" = "q", "Polygenní znak" = "poly",
                 "Struktura populace" = "str", "Binární znak" = "bin", "Bimodální znak" = "bim")
    if (basic) {
      types <- types[types != "bin"]; presets <- presets[presets != "bin"]
      updateRadioButtons(session, "data_source", selected = "sim")   # skryté volby vrátit na výchozí
      updateCheckboxInput(session, "compare_smr", value = FALSE)
      updateSliderInput(session, "m", value = 1000)
      updateNumericInput(session, "seed", value = 1)
    }
    updateSelectInput(session, "type", choices = types,
                      selected = if (input$type %in% types) input$type else "quant")
    updateSelectInput(session, "preset", choices = presets,
                      selected = if (input$preset %in% presets) input$preset else "q")
  })
  observeEvent(list(input$mode, input$type), {
    ch <- methods[[if (input$type == "bin") "bin" else "quant"]]
    if (input$mode == "basic") ch <- methods$quant[1:2]               # SMR a MLM
    updateSelectInput(session, "method", choices = ch,
                      selected = if (isolate(input$method) %in% ch) isolate(input$method) else ch[[1]])
  })

  snapshot <- function() {
    keys <- c("data_source", "type", "method", "n", "m", "nqtl", "h2", "prev", "struct", "seed", "k", "k_blink", "r2_cut")
    c(setNames(lapply(keys, function(k) input[[k]]), keys), list(file = input$file$datapath))
  }
  res <- eventReactive(input$go, {
    if (identical(input$data_source, "sim")) {
      d <- simulate(input$n, input$m, input$nqtl, input$h2, input$type, input$prev, input$struct, input$seed)
    } else {
      validate(need(!is.null(input$file) && nzchar(input$file$datapath), "Vyberte XLSX soubor nebo přepněte zdroj dat na simulaci."))
      sheets <- readxl::excel_sheets(input$file$datapath)
      data_sheet <- sheets[tolower(sheets) == "data"][1]
      if (is.na(data_sheet)) data_sheet <- sheets[1]
      raw <- tryCatch(as.data.frame(readxl::read_excel(input$file$datapath, sheet=data_sheet)),
                      error=function(e) NULL)
      validate(need(!is.null(raw), "List s daty se nepodařilo načíst."))
      required <- c("Animal_ID", "Phenotype", "Sex", "Age")
      validate(need(all(required %in% names(raw)), paste("V souboru chybí povinné sloupce:", paste(setdiff(required, names(raw)), collapse=", "))))
      validate(need(!anyNA(raw$Animal_ID) && all(nzchar(trimws(as.character(raw$Animal_ID)))), "Animal_ID nesmí být prázdné."))
      validate(need(!anyDuplicated(as.character(raw$Animal_ID)), "Animal_ID musí být jedinečné."))
      snp_cols <- grep("^SNP_", names(raw), value=TRUE)
      validate(need(length(snp_cols) > 0, "Nebyly nalezeny sloupce SNP_1, SNP_2, ..."))
      validate(need(!anyDuplicated(names(raw)), "Názvy sloupců musí být jedinečné."))
      validate(need(is.numeric(raw$Phenotype), "Phenotype musí být číselný; binární znak kódujte 0/1."))
      validate(need(all(is.finite(raw$Phenotype[!is.na(raw$Phenotype)])), "Phenotype obsahuje nekonečné nebo neplatné hodnoty."))
      # Sex může být kategoriální; Age musí být numerický nebo kategoriální bez prázdných hodnot.
      validate(need(!anyNA(raw$Sex) && !anyNA(raw$Age) && all(nzchar(trimws(as.character(raw$Sex)))) && all(nzchar(trimws(as.character(raw$Age)))), "Sex a Age nesmí obsahovat chybějící ani prázdné hodnoty."))
      validate(need(is.numeric(raw$Age) || is.factor(raw$Age) || is.character(raw$Age), "Age musí být numerický nebo kategoriální sloupec."))
      raw$Sex <- droplevels(as.factor(raw$Sex))
      if (is.character(raw$Age)) raw$Age <- droplevels(as.factor(raw$Age))
      raw <- raw[!is.na(raw$Phenotype), , drop=FALSE]
      validate(need(nrow(raw) >= 20, "Po odstranění chybějících fenotypů zůstalo méně než 20 jedinců."))
      # Rozlišit prázdné buňky od neplatného textu: nenumerické neprázdné buňky jsou chyba, nikoli NA k imputaci.
      for (nm in snp_cols) {
        original <- raw[[nm]]
        numeric_value <- suppressWarnings(as.numeric(as.character(original)))
        invalid <- !is.na(original) & trimws(as.character(original)) != "" & is.na(numeric_value)
        validate(need(!any(invalid), paste0("SNP ", nm, " obsahuje nenumerické genotypy. Použijte pouze 0, 1, 2 nebo prázdnou buňku.")))
        raw[[nm]] <- numeric_value
      }
      Z0 <- as.matrix(raw[, snp_cols, drop=FALSE])
      validate(need(all(is.na(Z0) | (is.finite(Z0) & Z0 %in% c(0,1,2))), "Genotypy musí být 0, 1 nebo 2; nekonečné a jiné hodnoty nejsou povoleny."))
      input_missing <- mean(is.na(Z0))
      imputed_mask <- is.na(Z0)
      missing_rate <- colMeans(is.na(Z0))
      keep_missing <- missing_rate <= 0.10
      Z0 <- Z0[, keep_missing, drop=FALSE]
      missing_rate <- missing_rate[keep_missing]
      validate(need(ncol(Z0) > 0, "Žádný SNP neprošel limitem chybějících genotypů 10 %."))
      for (j in seq_len(ncol(Z0))) {
        validate(need(any(is.finite(Z0[,j])), paste("SNP", colnames(Z0)[j], "obsahuje pouze chybějící genotypy.")))
        Z0[is.na(Z0[,j]),j] <- mean(Z0[,j], na.rm=TRUE)
      }
      keep_var <- apply(Z0, 2, function(x) is.finite(var(x)) && var(x) > 0)
      Z <- Z0[, keep_var, drop=FALSE]
      imputed_mask <- imputed_mask[, keep_var, drop=FALSE]
      missing_rate <- missing_rate[keep_var]
      validate(need(ncol(Z) > 0, "Po odstranění monomorfních SNP nezůstal žádný marker."))
      X <- model.matrix(~ Sex + Age, raw)
      validate(need(qr(X)$rank == ncol(X), "Kovariáty Sex a Age jsou kolineární nebo konstantní; zkontrolujte jejich kódování."))
      validate(need(nrow(Z) > ncol(X) + 2, "Počet jedinců je příliš malý vzhledem k počtu kovariát."))
      validate(need(length(unique(raw$Phenotype)) > 1, "Fenotyp je konstantní; nelze testovat asociaci."))
      sheets_lower <- tolower(sheets)
      has_map <- "map" %in% sheets_lower
      if (has_map) {
        map_sheet <- sheets[match("map", sheets_lower)]
        map_raw <- tryCatch(as.data.frame(readxl::read_excel(input$file$datapath, sheet=map_sheet)), error=function(e) NULL)
        validate(need(!is.null(map_raw), "List 'map' existuje, ale nepodařilo se jej načíst."))
        map_required <- c("SNP", "Chromosome", "Position")
        validate(need(all(map_required %in% names(map_raw)), "List 'map' musí obsahovat sloupce SNP, Chromosome a Position."))
        validate(need(!anyNA(map_raw$SNP) && !anyDuplicated(as.character(map_raw$SNP)), "Ve sloupci map$SNP jsou prázdné nebo duplicitní identifikátory."))
        validate(need(all(colnames(Z) %in% as.character(map_raw$SNP)), "Mapovací list neobsahuje všechny analyzované SNP."))
        map_raw <- map_raw[match(colnames(Z), as.character(map_raw$SNP)), , drop=FALSE]
        chr_values <- trimws(as.character(map_raw$Chromosome))
        pos_values <- suppressWarnings(as.numeric(map_raw$Position))
        validate(need(all(!is.na(chr_values) & nzchar(chr_values)) && all(is.finite(pos_values) & pos_values > 0),
                      "Každý SNP v mapě musí mít neprázdný chromozom a kladnou číselnou pozici."))
        # Kontrola jednoznačného pořadí pozic v rámci chromozomu.
        validate(need(!anyDuplicated(paste(chr_values, pos_values, sep="__")), "Mapa obsahuje duplicitní kombinaci chromozomu a pozice."))
        d <- list(y=as.numeric(raw$Phenotype), Z=Z, X=X, qtl=integer(0), chr=chr_values,
                  pos=pos_values, map_is_synthetic=FALSE, map_warning=NULL,
                  missing_rate=missing_rate, input_missing=input_missing, imputed=imputed_mask,
                  animal_id=as.character(raw$Animal_ID), phenotype_type="vlastní data")
      } else {
        d <- list(y=as.numeric(raw$Phenotype), Z=Z, X=X, qtl=integer(0),
                  chr=rep("syntetický", ncol(Z)), pos=seq_len(ncol(Z)), map_is_synthetic=TRUE,
                  map_warning="Soubor neobsahuje list 'map'; Manhattan graf používá pouze pořadí markerů. U reálných dat doplňte skutečnou mapu.",
                  missing_rate=missing_rate, input_missing=input_missing, imputed=imputed_mask,
                  animal_id=as.character(raw$Animal_ID), phenotype_type="vlastní data")
      }
    }
    d$method <- input$method
    d$set <- snapshot()
    d$bin <- all(d$y %in% 0:1)
    if (identical(input$data_source, "file")) {
      validate(need((d$bin && input$type == "bin") || (!d$bin && input$type != "bin"),
                    "Nastavení Typ znaku neodpovídá načtenému fenotypu. Pro 0/1 zvolte Binární; pro spojitý fenotyp zvolte Kvantitativní nebo Bimodální."))
    }
    validate(need(length(unique(d$y)) > 1, "Fenotyp musí obsahovat alespoň dvě různé hodnoty."))
    validate(need(d$bin || !d$method %in% c("logit", "trend"), "Tato metoda vyžaduje fenotyp 0/1."))
    validate(need(!d$bin || length(unique(d$y)) == 2, "Binární fenotyp musí obsahovat obě třídy 0 i 1."))
    validate(need(d$method != "mlm" || !d$bin, "Lineární MLM na binárním fenotypu není v této verzi dostupný; použijte logistickou regresi nebo neadjustovaný test trendu."))
    withProgress(message = "Počítám…", {
      d$r <- if (d$method == "step") {
        scan_step(d$y, d$Z, d$X, input$k)
      } else if (d$method == "blink_edu") {
        scan_blink_edu(d$y, d$Z, d$X, input$k_blink, input$r2_cut)
      } else {
        if (d$method == "mlm") scan_mlm(d$y, d$Z, d$X, d$chr) else if (d$method == "trend") scan_trend(d$y, d$Z, d$X, d$imputed) else funs[[d$method]](d$y, d$Z, d$X)
      }
      # Pro srovnávací duchový graf (pouze spojitý znak)
      d$smr_ref <- if (!d$bin && d$method != "lm") scan_lm(d$y, d$Z, d$X) else NULL
    })
    d$r$snp <- colnames(d$Z)
    allele_freq <- colMeans(d$Z, na.rm=TRUE) / 2
    d$allele_freq <- allele_freq
    d$maf <- pmin(allele_freq, 1-allele_freq)
    d$score <- if (d$method == "rr") abs(d$r$beta) else -log10(pmax(d$r$p, .Machine$double.xmin))
    d$score[!is.finite(d$score)] <- NA_real_
    o <- head(order(d$score, decreasing = TRUE), 30)
    updateSelectInput(session, "snp", choices = d$r$snp[o])
    d
  })

  # významné SNP podle zvolené korekce
  sig <- reactive({
    req(input$go > 0)
    d <- res()
    if (d$method == "rr") return(logical(nrow(d$r)))
    is.finite(d$r$p) & p.adjust(d$r$p, input$corr) < .05
  })

  # schéma principu: pevná ilustrační data (bez náhodných čísel)
  output$principle <- renderPlot({
    op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1), cex = 1); on.exit(par(op))
    hi <- "#D55E00"; lo <- "#1F4E5F"
    # 1) genotypy
    G <- rbind(c(1,0,0,2,1), c(0,1,0,1,2), c(2,0,1,0,1), c(1,2,1,1,0), c(0,1,2,2,1), c(1,0,2,0,0))
    plot(NULL, xlim = c(.5, 5.5), ylim = c(6.5, .5), axes = FALSE, xlab = "", ylab = "jedinci",
         main = "1. Genotypy 0 / 1 / 2")
    rect(2.5, .5, 3.5, 6.5, col = hi, border = NA)
    text(col(G), row(G), G, cex = 1.3)
    axis(1, 1:5, paste0("SNP", 1:5), tick = FALSE)
    # 2) boxplot jednoho SNP
    y <- lapply(c(10, 12, 14), function(mu) mu + 1.3 * qnorm(ppoints(25)))
    boxplot(y, names = 0:2, col = hi, xlab = "genotyp SNP3", ylab = "fenotyp", main = "2. Test jednoho SNP → P")
    lines(1:3, c(10, 12, 14), lwd = 3)
    # 3) mnoho testů
    plot(NULL, xlim = c(0, 4), ylim = c(0, 3), axes = FALSE, xlab = "", ylab = "", main = "3. Totéž pro tisíc SNP → tisíc P")
    k <- 0
    for (r in 2:0) for (s in 0:3) {
      k <- k + 1
      slope <- c(.02, -.05, .6, .08, -.1, .03, .12, -.02, .05, -.07, .01, .09)[k]
      rect(s + .08, r + .08, s + .92, r + .92, border = if (k == 3) hi else "grey70", lwd = if (k == 3) 3 else 1)
      x <- s + c(.25, .5, .75)
      lines(x, r + .5 + slope * c(-.5, 0, .5), col = "grey40")
      points(x, r + .5 + slope * c(-.5, 0, .5), pch = 19, col = if (k == 3) hi else lo)
      text(s + .5, r + .18, paste0("SNP", k), cex = .8)
    }
    # 4) Manhattan
    p <- ppoints(100)[(seq_len(100) * 37) %% 100 + 1]
    v <- -log10(p); v[3] <- 6; v[2] <- 3.8; v[4] <- 4.2
    plot(v, pch = 19, col = lo, ylim = c(0, 6.5), xlab = "SNP podle polohy", ylab = "-log10(P)",
         main = "4. Manhattan plot")
    points(3, v[3], pch = 19, col = hi, cex = 1.8)
    abline(h = -log10(.05 / 1000), lty = 2, col = hi)
    text(100, -log10(.05 / 1000), "práh významnosti", adj = c(1, -.5))
  })

  output$stale <- renderUI({
    req(input$go > 0)
    if (!identical(res()$set, snapshot()))
      div(class = "note-box", tags$b("Nastavení se změnilo. Grafy a tabulky patří k předchozímu běhu: stiskněte „Spustit analýzu“."))
  })
  output$vardec <- renderTable(res()$vardec, digits = 2)

  # QTL: nalezen přímo, přes sousední SNP (do 3 pozic na stejném chromozomu), nebo vůbec
  qtl_table <- reactive({
    d <- res(); req(length(d$qtl) > 0); hit <- which(sig()); q <- d$qtl
    found <- vapply(q, function(j) if (j %in% hit) "přímo" else
      if (any(abs(hit - j) <= 3 & d$chr[hit] == d$chr[j])) "přes souseda" else "ne", character(1))
    maf <- colMeans(d$Z[, q, drop = FALSE]) / 2
    data.frame(SNP = colnames(d$Z)[q], MAF = pmin(maf, 1 - maf),
      "Simulovaný efekt" = d$qtl_effect, "Major gen" = ifelse(q %in% d$major_snp, "ano (+4)", ""),
      "Odhad beta" = d$r$beta[q], P = format(d$r$p[q], digits = 2), Nalezen = found, check.names = FALSE)
  })
  output$qtltab <- renderTable(qtl_table(), digits = 3)

  runs <- reactiveVal(NULL)
  observeEvent(input$save_run, {
    req(input$go > 0); d <- res(); s <- d$set; hit <- which(sig())
    sim <- length(d$qtl) > 0; rr <- d$method == "rr"
    lam <- if (rr) NA else median(qchisq(d$r$p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(.5, 1)
    false <- if (sim && !rr) sum(vapply(hit, function(h) !any(abs(h - d$qtl) <= 3 & d$chr[h] == d$chr[d$qtl]), logical(1))) else NA
    runs(rbind(runs(), data.frame("Běh" = NROW(runs()) + 1L, Metoda = d$method, Znak = s$type,
      N = nrow(d$Z), SNP = ncol(d$Z), QTL = if (sim) length(d$qtl) else NA, h2 = if (sim) s$h2 else NA,
      Struktura = if (sim) s$struct else NA, "Číslo simulace" = if (sim) s$seed else NA, Korekce = input$corr,
      "Významné" = if (rr) NA else length(hit), lambda = lam,
      "Nalezené QTL" = if (sim && !rr) sum(qtl_table()$Nalezen != "ne") else NA,
      "Falešné" = false, check.names = FALSE)))
  })
  observeEvent(input$clear_runs, runs(NULL))
  output$runs <- renderTable(runs(), digits = 2)

  output$summary <- renderUI({
    req(input$go > 0)
    d <- res()
    if (d$method == "rr") return(note("RR-BLUP odhaduje efekty (GEBV), netestuje významnost. Sledujte, kde leží největší efekty."))
    hit <- which(sig())
    pv <- d$r$p[is.finite(d$r$p) & d$r$p > 0 & d$r$p <= 1]
    lam <- if (length(pv)) median(qchisq(pv, 1, lower.tail=FALSE), na.rm=TRUE) / qchisq(.5,1) else NA_real_
    near <- function(a, b) abs(a - b) <= 3 & d$chr[a] == d$chr[b]
    found <- sum(vapply(d$qtl, function(q) any(near(q, hit)), logical(1)))
    false <- sum(vapply(hit, function(h) !any(near(h, d$qtl)), logical(1)))
    sel_n <- if (d$method %in% c("step", "blink_edu")) length(attr(d$r, "sel")) else NULL
    tagList(
      vbox("Významných SNP", length(hit)),
      vbox("Inflační faktor λ", fmt(lam), COL[["A"]]),
      if (!is.null(sel_n)) vbox("Pseudo-QTN kofaktorů", sel_n, COL[["A"]]),
      if (length(d$qtl)) tagList(vbox("Nalezené QTL", paste(found, "z", length(d$qtl)), COL[["E"]]),
                                 vbox("Významné SNP mimo ±3 markery od QTL", false, COL[["I"]])),
      if (is.finite(lam) && lam > 1.1) note("<b>Pozor:</b> λ > 1,1 ukazuje na inflaci. Příčinou může být struktura populace, příbuznost, polygenie nebo artefakt dat.")
      else if (is.finite(lam)) div(class = "ok-box", "λ nepřekračuje 1,1; výraznou inflaci nevidíme. Samo o sobě to nedokazuje správnost modelu.")
      else note("Inflační faktor nelze vypočítat z dostupných P-hodnot."))
  })

  output$qc_table <- renderTable({
    req(input$go > 0); d <- res()
    data.frame(SNP=head(d$r$snp, 20), Frekvence_sledované_alely=round(head(d$allele_freq,20),3),
               MAF=round(head(d$maf,20),3), Chybějící=round(100*head(d$missing_rate,20),1),
               Variabilita=round(head(apply(d$Z,2,var),20),3), check.names=FALSE)
  }, striped=TRUE, hover=TRUE)
  output$data_note <- renderUI({
    req(input$go > 0); d <- res()
    tagList(
      p(HTML(paste0("Počet jedinců: <b>", nrow(d$Z), "</b>; počet analyzovaných SNP: <b>", ncol(d$Z), "</b>. Model zahrnuje fixní kovariáty Sex a Age."))),
      p("Frekvence sledované alely p = průměr dávky / 2; MAF = min(p, 1−p). Beta se vztahuje ke konkrétní alele kódované dávkou 0/1/2, zatímco MAF vždy označuje méně častou alelu. Aplikace MAF zobrazuje, ale automaticky nevyřazuje SNP podle prahu MAF. Genotypové chybějící hodnoty do 10 % se pro tuto výukovou analýzu doplní průměrem dávky; nejde o doporučenou náhradu imputace v reálném GWAS."),
      p("Automatický filtr HWE zde není zapnutý; u reálných dat je nutné HWE posuzovat v odpovídajících populačních skupinách. Chybějící genotypy do 10 % se doplňují průměrnou dávkou; celkový podíl chybějících genotypů před imputací je ", fmt(100*d$input_missing,1), " %.") ,
      if (length(d$qtl)) p("Simulované QTL je v souhrnu považováno za zachycené, pokud se významný SNP nachází do ±3 markerových pozic na stejném schematickém chromozomu. Je to výukové pravidlo, nikoli biologická definice lokalizace QTL."),
      if (!is.null(d$map_warning)) note(d$map_warning) else if (isTRUE(d$map_is_synthetic)) note("Simulovaná chromozomová mapa je pouze schematická; poloha bodu na ose X není fyzická pozice v genomu."),
      if (!is.null(attr(d$r,"warning"))) note(attr(d$r,"warning"))
    )
  })
  th <- theme_minimal(base_size = 14)
  output$hist <- renderPlot({ req(input$go > 0); ggplot(data.frame(y = res()$y), aes(y)) +
    geom_histogram(bins = 30, fill = COL[["A"]], colour = "white") + th +
    labs(title = "Rozložení fenotypu", x = "Fenotyp", y = "Počet") })

  output$manhattan <- renderPlot({
    req(input$go > 0); d <- res()
    sel_names <- attr(d$r, "sel")
    is_cof <- !is.null(sel_names) & (d$r$snp %in% sel_names)
    xcoord <- if (!is.null(d$pos) && !isTRUE(d$map_is_synthetic)) {
      chr_levels <- unique(d$chr)
      chr_num <- match(d$chr, chr_levels)
      chr_max <- vapply(chr_levels, function(cc) max(d$pos[d$chr == cc], na.rm=TRUE), numeric(1))
      chr_min <- vapply(chr_levels, function(cc) min(d$pos[d$chr == cc], na.rm=TRUE), numeric(1))
      span <- chr_max - chr_min
      gap <- if (length(unique(d$pos)) > 1) stats::median(diff(sort(unique(d$pos)))) else 1
      if (!is.finite(gap) || gap <= 0) gap <- 1
      offsets <- c(0, cumsum(span[-length(span)] + gap))
      d$pos - chr_min[chr_num] + offsets[chr_num]
    } else seq_along(d$score)
    df <- data.frame(
      i = xcoord,
      s = d$score,
      snp = d$r$snp,
      k = ifelse(is_cof, "kofaktor",
                 ifelse(sig(), "významný", ifelse(match(d$chr, unique(d$chr)) %% 2 == 0, "chr B", "chr A")))
    )
    p <- ggplot() +
      {if (length(d$qtl) && isTRUE(d$map_is_synthetic)) geom_vline(xintercept=d$qtl, colour=COL[["E"]], linetype=3) else NULL}

    if (isTRUE(input$compare_smr) && !is.null(d$smr_ref) && d$method != "rr") {
      df_smr <- data.frame(i = xcoord, s = -log10(pmax(d$smr_ref$p, .Machine$double.xmin)))
      p <- p + geom_point(data = df_smr, aes(i, s), colour = "grey65", alpha = 0.4, size = 1.4)
    }

    p <- p +
      geom_point(data = df[df$k != "kofaktor", ], aes(i, s, colour = k), size = 1.8) +
      geom_point(data = df[df$k == "významný", ], aes(i, s), shape = 17, size = 2.8, colour = COL[["D"]]) +
      scale_colour_manual(values = c("chr A" = COL[["P"]], "chr B" = COL[["G"]],
                                     "významný" = COL[["D"]], "kofaktor" = "#8C3B00"),
                          guide = "none") +
      th +
      labs(title = paste0(if (d$method == "rr") "Velikost odhadovaných SNP efektů" else if (isTRUE(d$map_is_synthetic)) "Schematický Manhattan plot" else "Manhattan plot",
                          if (length(d$qtl)) " (fialové čáry = simulovaná QTL)" else " (bez známé polohy QTL)",
                          if (any(is_cof)) "; tmavě hnědé kosočtverce = vybrané kofaktory" else ""),
           subtitle = if (isTRUE(d$map_is_synthetic)) "Pořadí SNP a chromozomy jsou schematické; nejde o fyzické genomové souřadnice." else NULL,
           x = if (isTRUE(d$map_is_synthetic)) "Pořadí SNP (schematické chromozomy)" else "Pozice SNP (kumulativně podle chromozomů)",
           y = if (d$method == "rr") "Absolutní hodnota odhadnutého efektu" else "-log10(P)")

    if (any(is_cof)) {
      df_cof <- df[df$k == "kofaktor", ]
      p <- p +
        geom_point(data = df_cof, aes(i, s), shape = 18, size = 4.2, colour = "#8C3B00") +
        geom_text(data = df_cof, aes(i, s, label = snp), vjust = -1.0, size = 3.5, colour = "#8C3B00", fontface = "bold")
    }
    if (d$method != "rr") {
      ok <- d$r$p[sig()]
      adj <- p.adjust(d$r$p, input$corr)
      prah <- if (input$corr == "BH") {
        ii <- which(is.finite(adj) & adj < .05)
        if (length(ii)) max(d$r$p[ii], na.rm=TRUE) else NA_real_
      } else if (input$corr == "bonferroni") 0.05 / nrow(d$r) else 0.05
      if (!is.na(prah)) p <- p + geom_hline(yintercept = -log10(prah), colour = COL[["D"]], linetype = 2) +
        annotate("text", x = 1, y = -log10(prah), hjust = 0, vjust = -0.5, colour = COL[["D"]],
                 label = sprintf("práh P = %.1e", prah))
    }
    p
  })

  output$corrtab <- renderTable({
    req(input$go > 0); d <- res(); req(d$method != "rr")
    data.frame(Korekce = c("Bonferroni", "FDR (BH)", "Žádná"),
               "Významných SNP" = sapply(c("bonferroni", "BH", "none"),
                 function(k) sum(p.adjust(d$r$p, k) < 0.05, na.rm = TRUE)), check.names = FALSE)
  })

  output$qq <- renderPlot({
    req(input$go > 0); d <- res(); req(d$method != "rr")
    pv <- d$r$p[is.finite(d$r$p) & d$r$p >= 0 & d$r$p <= 1]
    req(length(pv) > 0)
    obs <- sort(-log10(pmax(pv, .Machine$double.xmin)), decreasing=TRUE)
    ggplot(data.frame(e = -log10(ppoints(length(obs))), o = obs), aes(e, o)) +
      geom_abline(colour = COL[["D"]]) + geom_point(colour = COL[["A"]]) + th +
      labs(title = "QQ plot", x = "Očekávané -log10(P)", y = "Pozorované -log10(P)")
  })

  output$top <- renderTable({
    req(input$go > 0); d <- res()
    sel_names <- attr(d$r, "sel")
    i <- head(order(d$score, decreasing = TRUE), 10)
    data.frame(d$r[i, c("snp", "beta", "se")], P = ifelse(is.finite(d$r$p[i]), format(d$r$p[i], digits=3), "netestováno"),
               QTL = ifelse(i %in% d$qtl, "ano", ""),
               Kofaktor = ifelse(!is.null(sel_names) & d$r$snp[i] %in% sel_names, "ano", ""))
  }, digits = 3)

  output$ml_panel <- renderUI({
    req(input$go > 0); d <- res()
    if (!d$method %in% c("step", "blink_edu")) return(NULL)
    tagList(
      h4("Historie rozhodování vícelokusového modelu"),
      tableOutput("ml_history"),
      h5("Korelace LD (r²) mezi vybranými kofaktory"),
      verbatimTextOutput("ml_ld"),
      hr()
    )
  })

  output$ml_history <- renderTable({
    req(input$go > 0); d <- res()
    attr(d$r, "history")
  }, striped = TRUE, hover = TRUE, bordered = TRUE)

  output$ml_ld <- renderPrint({
    req(input$go > 0); d <- res()
    sel <- attr(d$r, "sel")
    if (is.null(sel) || length(sel) < 2) {
      cat("Pro výpočet matice r² jsou potřeba alespoň 2 vybrané kofaktory.\n")
    } else {
      round(cor(d$Z[, sel, drop = FALSE])^2, 3)
    }
  })

  output$geno <- renderPlot({
    req(input$go > 0); d <- res(); req(input$snp %in% colnames(d$Z))
    j <- match(input$snp, colnames(d$Z)); g <- d$Z[,j]
    # Frakční dávky jsou imputované průměrem; nejsou zaokrouhlovány na pozorovaný genotyp.
    imp <- if (!is.null(d$imputed)) d$imputed[,j] else rep(FALSE, length(g))
    dd <- data.frame(genotype=g, phenotype=d$y, imputed=imp)
    if (d$bin) {
      ggplot(dd, aes(x=factor(round(genotype), levels=0:2), y=phenotype)) +
        stat_summary(fun=mean, geom="col", fill=COL[["G"]], na.rm=TRUE) +
        geom_point(data=dd[dd$imputed,,drop=FALSE], aes(x=factor(round(genotype), levels=0:2), y=phenotype),
                   colour=COL[["D"]], position=position_jitter(width=.12), size=2) + th +
        labs(x="Genotyp (0/1/2); oranžově imputované dávky", y="Podíl případů", title="Podíl případů podle genotypu")
    } else {
      ggplot(dd, aes(x=factor(round(genotype), levels=0:2), y=phenotype)) +
        geom_boxplot(fill=COL[["G"]], na.rm=TRUE) +
        geom_point(data=dd[dd$imputed,,drop=FALSE], aes(x=factor(round(genotype), levels=0:2), y=phenotype),
                   colour=COL[["D"]], position=position_jitter(width=.12), size=2) + th +
        labs(x="Genotyp (0/1/2); oranžově imputované dávky", y="Fenotyp",
             title="Fenotyp podle genotypu (imputované dávky jsou označeny)")
    }
  })

  output$geno_note <- renderUI({
    req(input$go > 0, input$snp %in% colnames(res()$Z))
    d <- res(); j <- match(input$snp, d$r$snp)
    b <- d$r$beta[j]
    if (d$method == "rr" && is.finite(b))
      return(note(paste0("RR-BLUP odhad efektu = ", fmt(b,3), ". Jde o společný penalizovaný odhad používaný pro predikci, nikoli o jednomarkerový asociační efekt; metoda neposkytuje P-hodnotu.")))
    if (d$method == "logit" && is.finite(b))
      return(note(paste0("Logistický koeficient β = ",fmt(b,3)," je změna logaritmu šance na jednu kopii kódované alely; OR = exp(β) = ",fmt(exp(b),3),". Asociace není důkaz kauzality.")))
    if (d$method == "trend") return(note("Cochran-Armitageův test trendu poskytuje P-hodnotu trendu, nikoli odhad β nebo OR; test je neadjustovaný."))
    if (!is.finite(b)) return(note("U této metody není k dispozici odhad efektu nebo jej nelze spolehlivě určit."))
    direction <- if (b > 0) "vyšší počet kopií alely souvisí s vyšší hodnotou fenotypu" else if (b < 0) "vyšší počet kopií alely souvisí s nižší hodnotou fenotypu" else "odhadnutý efekt je nulový"
    note(paste0("Odhad β = ", fmt(b,3), ": ", direction,
                ". Jde o asociaci po zohlednění kovariát v daném modelu, nikoli o důkaz kauzality."))
  })

  output$steps <- renderPrint({
    req(input$go > 0); d <- res(); req(input$snp %in% colnames(d$Z))
    j_snp <- match(input$snp, colnames(d$Z))
    x <- d$Z[, input$snp]; y <- d$y; m <- ncol(d$Z)
    imputed_n <- if (!is.null(d$imputed)) sum(d$imputed[,j_snp]) else 0
    if (d$method %in% c("step", "blink_edu")) {
      cat("Pořadí výběru SNP do kovariát:", paste(attr(d$r, "sel"), collapse = ", "), "\n\n")
    }
    cat("Ruční ilustrace níže je oddělena od výsledku zvolené metody. SMR = jednomarkerová lineární regrese (nikoli Mendelian randomization).\n")
    cat("Výsledek zvolené metody je uveden samostatně na konci; MLM používá genomickou příbuznost (LOCO, pokud je mapa vícechromozomová), RR-BLUP společně odhaduje SNP efekty a vícelokusové metody přidávají kofaktory.\n")
    cat("\n1) Počty pozorovaných genotypů (imputované hodnoty nejsou započteny jako pozorované genotypy):\n")
    observed <- if (!is.null(d$imputed)) !d$imputed[,j_snp] else rep(TRUE,length(x))
    print(table(genotyp = round(x[observed])))
    cat("Počet imputovaných genotypových dávek:", imputed_n, "\n")
    cat(sprintf("\n2) Frekvence kódované alely p = %.3f; MAF = %.3f\n", mean(x) / 2, min(mean(x)/2,1-mean(x)/2)))
    if (d$bin) {
      cat("\n3) Kontingenční tabulka (pouze pozorované genotypy):\n"); print(table(y = y[observed], genotyp = round(x[observed])))
      cat("\n4) Cochran-Armitageův test trendu: testuje monotónní trend podílu případů přes dávky 0/1/2; je neadjustovaný a nekontroluje kovariáty.\n")
      s <- 0:2; g <- round(x[observed]); yy <- y[observed]
      ni <- sapply(s, function(k) sum(g == k)); ri <- sapply(s, function(k) sum(yy[g == k]))
      N <- sum(ni); ph <- sum(ri) / N
      U <- sum(s * (ri - ni * ph))
      V <- ph * (1 - ph) * (sum(ni * s^2) - sum(ni * s)^2 / N)
      print(data.frame(genotyp = s, n_i = ni, r_i = ri, podil = round(ri / ni, 3)), row.names = FALSE)
      cat(sprintf("N = %d, p = %.3f\nČitatel: (suma s_i*(r_i - n_i*p))^2 = (%.3f)^2 = %.3f\n", N, ph, U, U^2))
      cat(sprintf("Jmenovatel: p*(1-p)*(suma n_i*s_i^2 - (suma n_i*s_i)^2/N) = %.3f\n", V))
      if (V > 0) cat(sprintf("chi2 = %.3f, P = %.3g\n", U^2 / V, pchisq(U^2 / V, 1, lower.tail = FALSE)))
      else cat("Test nelze spočítat (jen jeden genotyp nebo jedna třída).\n")
      cat("\n5) Logistická regrese (s kovariátami):\n")
      dat <- data.frame(y=y, d$X[, -1, drop=FALSE], x=x, check.names=FALSE)
      names(dat)[ncol(dat)] <- "x"
      fit <- tryCatch(glm(y ~ ., data=dat, family=binomial()), error=function(e) NULL)
      if (is.null(fit) || !isTRUE(fit$converged) || !("x" %in% rownames(summary(fit)$coefficients))) cat("Model nekonvergoval nebo nelze oddělit efekt SNP; možná separace či kolinearita.\n") else {
        b <- summary(fit)$coefficients["x", ]
        print(b); cat("OR = exp(beta) =", exp(b[1]), "\n")
      }
    } else {
      cat("\n3) Jednoduchá regrese bez kovariát (ručně):\n")
      sxy <- sum((x - mean(x)) * (y - mean(y))); sxx <- sum((x - mean(x))^2)
      cat(sprintf("Sxy = %.2f, Sxx = %.2f, beta = Sxy/Sxx = %.4f\n", sxy, sxx, sxy / sxx))
      cat("\n4) Model s kovariátami: lm(y ~ X + x)\n")
      dat <- data.frame(y=y, d$X, x=x, check.names=FALSE)
      names(dat)[ncol(dat)] <- "x"
      cf <- tryCatch(summary(lm(y ~ . - 1, data=dat))$coefficients, error=function(e) NULL)
      if (is.null(cf) || !("x" %in% rownames(cf))) cat("Efekt SNP nelze v tomto modelu samostatně odhadnout (možná kolinearita).\n")
      else print(cf["x", ])
    }
    cat(sprintf("\n5) Zvolená korekce: %s; počet testovaných SNP = %d.\n", input$corr, m))
    if (input$corr == "bonferroni") cat(sprintf("Bonferroniho práh = 0,05/%d = %.2e\n", m, .05/m))
    if (input$corr == "BH") cat("FDR (Benjamini-Hochberg) kontroluje očekávaný podíl falešných objevů mezi označenými nálezy; nejde o jednotný pevný práh P.\n")
    if (input$corr == "none") cat("Bez korekce: při mnoha testech roste riziko falešně pozitivních výsledků.\n")
    cat("\nVýsledek zvolené metody:\n"); print(d$r[d$r$snp == input$snp, ], row.names = FALSE)
  })

  output$dl <- downloadHandler(filename = "gwas_krok_za_krokem.R",
    content = function(file) writeLines(enc2utf8(student), file, useBytes = TRUE))
  output$dl_farm_blink <- downloadHandler(
    filename = "farmcpu_blink_rMVP_GAPIT.R",
    content = function(file) writeLines(enc2utf8(farm_code), file, useBytes = TRUE)
  )
  output$template <- downloadHandler(filename = "snp_data_sablona.xlsx", content=function(file) {
    if (!requireNamespace("writexl", quietly=TRUE)) stop("Pro vytvoření XLSX šablony nainstalujte balíček writexl.")
    set.seed(42)
    n <- 120; m <- 24
    chr <- rep(1:3, each=8)
    Z <- matrix(0, nrow=n, ncol=m)
    for (cc in unique(chr)) {
      jj <- which(chr == cc)
      for (h in 1:2) {
        latent <- matrix(rnorm(n*length(jj)), nrow=n)
        if (length(jj)>1) for (k in 2:length(jj)) latent[,k] <- .65*latent[,k-1] + sqrt(1-.65^2)*latent[,k]
        pp <- runif(length(jj),.2,.8)
        Z[,jj] <- Z[,jj] + (latent < matrix(rep(qnorm(pp),each=n),nrow=n))*1
      }
    }
    sex <- rep(c("F","M"),length.out=n)
    age <- sample(1:5,n,replace=TRUE)
    phenotype <- 100 + 2.5*Z[,c(3,14,20)]%*%c(1,-.8,1.2) + 1.5*(sex=="M") + .7*age + rnorm(n,0,6)
    example <- data.frame(Animal_ID=paste0("DEMO_",seq_len(n)), Phenotype=round(as.numeric(phenotype),2),
                          Sex=sex, Age=age, as.data.frame(Z, check.names=FALSE))
    names(example)[5:ncol(example)] <- paste0("SNP_",seq_len(m))
    map <- data.frame(SNP=paste0("SNP_",seq_len(m)), Chromosome=chr,
                      Position=unlist(lapply(1:3,function(cc) seq(100000, by=100000, length.out=8))))
    readme <- data.frame(Sloupec=c("Animal_ID","Phenotype","Sex","Age","SNP_1...","map"),
      Popis=c("Jedinečný identifikátor jedince; demonstrační ID začínají DEMO_","Syntetický spojitý fenotyp; nahraďte vlastním fenotypem","Kategorie pohlaví; povinná kovariáta v této verzi","Číselný věk; povinná kovariáta v této verzi","Syntetické genotypy 0/1/2 jako počet kopií kódované alely","List map: jeden řádek na SNP, sloupce SNP, Chromosome, Position; souřadnice jsou pouze demonstrační"))
    writexl::write_xlsx(list(data=example, map=map, README=readme), path=file)
  })
  output$simcode <- renderUI(r_code_details(paste(deparse(simulate, control = "useSource"), collapse = "\n"), "Jak vznikají simulovaná data (R kód)"))
  output$code <- renderUI({ req(input$go > 0); r_code_details(paste(deparse(funs[[res()$method]], control="useSource"), collapse="\n")) })
}

shinyApp(ui, server)
