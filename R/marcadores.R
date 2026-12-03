# Coleta por marcador no GenBank, plantas (artigo conjunto com o tetrapoDNA; plano em
# ../tetrapoDNA/notas/artigo-marcadores.md, andamento em notas/artigo-marcadores.md).
#
# Consulta: nomes do painel (nome + sinônimos, [Organism]) AND FILTRO de marcador
# -> esummary dos IDs -> marcador pelo título (classifica_titulo). Plastoma
# parcial: o título não diz os genes, então vale a anotação (efetch ft).
# A parte do NCBI é a mesma de tetrapoDNA/R/marcadores.R.

# NCBI ---------------------------------------------------------------------------

EUTILS <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
.ultimo <- new.env(); .ultimo$t <- 0

ncbi_post <- function(rota, ...) {
  espera <- 1 / 8 - (as.numeric(Sys.time()) - .ultimo$t)
  if (espera > 0) Sys.sleep(espera)
  corpo <- list(..., tool = projeto_slug(), api_key = Sys.getenv("NCBI_API_KEY"))
  if (nzchar(Sys.getenv("NCBI_EMAIL"))) corpo$email <- Sys.getenv("NCBI_EMAIL")
  resp <- req_base(paste0(EUTILS, rota)) |> req_body_form(!!!corpo) |> req_perform()
  .ultimo$t <- as.numeric(Sys.time())
  resp
}

# Todos os UIDs de um termo (paginado)
ncbi_ids <- function(termo) {
  ids <- character(); inicio <- 0; total <- Inf
  while (inicio < total) {
    j <- ncbi_post("esearch.fcgi", db = "nuccore", term = termo, retmode = "json",
                   retmax = 5000, retstart = inicio) |> resp_body_json()
    total <- as.integer(j$esearchresult$count)
    ids <- c(ids, unlist(j$esearchresult$idlist))
    inicio <- inicio + 5000
  }
  unique(ids)
}

lotes <- function(x, n = 200) split(x, ceiling(seq_along(x) / n))

campo_sub <- function(tipo, valor, alvo) {
  t <- strsplit(tipo, "|", fixed = TRUE)[[1]]
  v <- strsplit(valor, "|", fixed = TRUE)[[1]]
  k <- match(alvo, t)
  k <- k[!is.na(k)]
  if (length(k) && k[1] <= length(v)) v[k[1]] else NA_character_
}

le_resumo <- function(r) {
  if (is.null(r$uids)) stop("resposta sem uids")
  map_dfr(r$uids, function(u) {
    x <- r[[u]]
    tibble(uid = u, acesso = x$caption %||% NA, titulo = x$title %||% NA,
           slen = as.integer(x$slen %||% NA), criado = x$createdate %||% NA,
           genoma = x$genome %||% NA, organismo = x$organism %||% NA,
           pais_resumo = campo_sub(x$subtype %||% "", x$subname %||% "",
                                   c("country", "geo_loc_name")))
  })
}

ncbi_resumo <- function(ids) {
  map_dfr(lotes(ids), \(l) ncbi_post("esummary.fcgi", db = "nuccore", id = paste(l, collapse = ","),
                                     retmode = "json") |> resp_body_json() |> (\(j) le_resumo(j$result))())
}

# Feature table: uma linha por qualificador
ncbi_anotacoes <- function(ids) {
  map_dfr(lotes(ids), function(l) {
    txt <- ncbi_post("efetch.fcgi", db = "nuccore", id = paste(l, collapse = ","),
                     rettype = "ft", retmode = "text") |> resp_body_string()
    linhas <- strsplit(txt, "\n", fixed = TRUE)[[1]]
    acesso <- ifelse(startsWith(linhas, ">Feature"),
                     sub("\\.\\d+$", "", map_chr(strsplit(linhas, "|", fixed = TRUE), \(p) p[2] %||% NA)),
                     NA)
    chave <- str_match(linhas, "^[<>]?\\d+\\t[<>]?\\d+\\t(\\S+)")[, 2]
    chave[startsWith(linhas, ">Feature")] <- ""
    tibble(linha = linhas, acesso = acesso, chave = chave) |>
      fill(acesso, chave) |>
      mutate(q = str_match(linha, "^\\t\\t\\t([^\\t]+)\\t?(.*)$")) |>
      transmute(acesso, chave, qual = q[, 2], valor = q[, 3]) |>
      filter(!is.na(qual))
  })
}

# Marcadores ---------------------------------------------------------------------
#
# rbcL, matK, ITS2 (e ITS, o conjunto ITS1-5.8S-ITS2) e trnL. O trnL do eDNA é o
# gene/íntron trnL(UAA): `trnL` é o título que nomeia o gene ou o íntron;
# `trnLF` soma os que só nomeiam o espaçador trnL-trnF (amplicon e-f, sem o íntron).
# Outros trnL (rpl32-trnL(UAG), ndhB-trnL(CAA), trnT-trnL) não contam.
# Plastoma completo conta para rbcL, matK e trnL; ITS não.

# ITS[Title] dá 0 no NCBI ("its" é palavra ignorada); trnL*[Title] pega trnL-F,
# trnL-UAA etc., que o NCBI guarda como um termo só.
FILTRO <- paste(c(
  "rbcL[Title]", "rbcL[Gene]", "(ribulose*[Title] AND large[Title])", # grafias: bisphosphate, biphosphate
  "matK[Title]", "matK[Gene]", "maturase[Title]", "trnK[Title]", # trnK: matK está no íntron
  "trnL*[Title]", "trnL*[Gene]", '"tRNA-Leu"[Title]',
  '"internal transcribed spacer"[Title]', '"internal transcribed spacers"[Title]',
  '"internal transcribed spacer 1"[Title]', '"internal transcribed spacer 2"[Title]',
  "ITS1*[Title]", "ITS2*[Title]", '"5.8S"[Title]',
  "(plastid[Filter] AND genome[Title])", "(chloroplast[Title] AND genome[Title])",
  # títulos que não dizem o gene: vale a anotação (conferência de 2026-12-03)
  "(plastid[Filter] AND sequence[Title] AND 50000:300000[SLEN])",
  '(plastid[Filter] AND plastid[Title] AND "partial sequence"[Title] AND 5000:50000[SLEN])',
  '"ETS-18S-ITS1-5.8S-ITS2-26S"[Title]', '"18S-ITS1-5.8S-ITS2-26S"[Title]', '"18S-ITS1-5.8S-ITS2-28S"[Title]'
), collapse = " OR ")

MARC <- c("rbcL", "matK", "ITS2", "trnL")
EXTRA <- c("ITS", "trnLF")

RE_PLASTOMA <- "(chloroplast|plastid|plastome|apicoplast)( DNA)?,? ?(complete|partial|nearly complete)? ?genome|plastome|(chloroplast|plastid)( DNA)?, complete sequence"
ic <- function(x, r) str_detect(x, regex(r, ignore_case = TRUE))

classifica_titulo <- function(titulo) {
  pla <- ic(titulo, RE_PLASTOMA) & !ic(titulo, "mitochondri|nuclear genome")
  # "chloroplast sequence" e "plastid, partial sequence" sem gene no título: parciais
  pla <- pla | (ic(titulo, "(chloroplast|plastid)( DNA)?,?( partial)? sequence") & !ic(titulo, "genes?\\b|spacer|intron|complete|mitochondri"))
  # "nearly complete" e "complete, partial sequence" ficam como parciais (vale a anotação)
  completo <- pla & ic(titulo, "complete") & !ic(titulo, "partial|nearly complete")
  # sem os espaçadores (atpB-rbcL, trnL-trnF, rpl32-trnL...), o que sobra são os genes
  t2 <- str_replace_all(titulo, regex(
    "\\b[a-z0-9.]+(\\s?\\([a-z]{3}\\))?[-/][a-z0-9.]+(\\s?\\([a-z]{3}\\))?\\s*(intergenic|intergenetic|IGS|spacer)(\\s*(spacer|region))*",
    ignore_case = TRUE), " ")
  rbcl <- ic(t2, "\\brbcL\\b(?!-like)|ribulose-?\\s?1,\\s?5[- ]bi(s-?)?phosphate carboxylase(/| )?(oxygenase)?,? ?(large|\\(?rbcL)|rubisco large")
  matk <- ic(t2, "\\bmatK\\b(?!-like)|\\bmaturase[ -]?K\\b(?!-like)")
  its_n <- ic(titulo, "internal transcribed spacers?\\s*(\\(?ITS\\)?)?[- ]*(2|II)\\b|internal transcribed spacers? 1 and 2|internal transcribed spacers 1,? 5\\.8S.* (and|,) 2|\\bITS[- ]?2\\b|\\bITS1[-, ]+5\\.8S( rRNA| rDNA)?[-, ]+(and )?ITS2")
  its1 <- ic(titulo, "internal transcribed spacers?\\s*(1|I)\\b|\\bITS[- ]?1\\b")
  its_g <- ic(titulo, "internal transcribed spacers?(?! ?(\\(ITS\\) )?[12])|\\bITS region\\b|\\bITS sequence\\b") & !its_n & !its1
  trnf <- ic(titulo, "\\btrnL\\s?(\\(UAA\\)|-UAA)?\\s?[-/ ]\\s?(trn)?F\\b|\\btrnLF\\b|\\btrnF\\b|tRNA-Phe")
  intron <- ic(titulo, "trnL\\s?(\\(UAA\\)|-UAA)?[^;,]{0,12}intron|tRNA-Leu[^;,]{0,20}intron|trnL\\s?(\\(UAA\\)|-UAA)")
  gene_l <- ic(t2, "\\btrnL\\b(?!\\s?[-(]\\s?(CAA|UAG))|tRNA-Leu(?!\\s?\\(?(CAA|UAG))")
  outro_l <- ic(titulo, "rpl32|trnT|ndhB|ycf2|ccsA|trnL\\s?[-(]\\s?(CAA|UAG)|rps4")
  regiao <- ic(titulo, "trnL\\s?(\\(UAA\\)|-UAA)?\\s?[-/]\\s?(trn)?F\\)? (region|gene region|sequence|genes?)|trnL and trnF")
  trnl <- intron | (gene_l & (trnf | !outro_l)) | regiao
  tibble(
    rbcL = rbcl | completo, matK = matk | completo,
    ITS2 = its_n, ITS = its_n & (its1 | ic(titulo, "spacers 1 and 2|ITS1[-, ]")) | its_g,
    trnL = trnl | completo, trnLF = trnl | trnf | completo,
    plastoma = pla, plast_parcial = pla & !completo,
    # título que não diz os genes: vale a anotação (plastoma parcial; íntron do trnK)
    ver_ft = plast_parcial | (!matk & ic(t2, "\\btrnK\\b|tRNA-Lys") & !ic(titulo, "matK|maturase"))
  )
}

# Gabarito: anotação (chave, gene, produto, nota) de cada registro
classifica_anotacao <- function(anot, resumo) {
  pt <- resumo |> transmute(acesso, pt = genoma %in% c("chloroplast", "plastid") | ic(titulo, "chloroplast|plastid|plastome")) |>
    distinct(acesso, .keep_all = TRUE)
  nuc <- c("gene", "product", "note", "standard_name", "gene_synonym")
  anot |>
    filter(chave != "source", qual %in% nuc) |>
    left_join(pt, by = "acesso") |>
    mutate(
      pt = coalesce(pt, FALSE),
      gp = qual %in% c("gene", "product", "gene_synonym"),
      rbcL = (gp & ic(valor, "^rbcL$|^ribulose.*(large|rbcL)|rubisco large")) |
        (qual == "note" & ic(valor, "^rbcL$|\\brbcL gene")),
      matK = (gp & ic(valor, "^matK$|maturase[ -]?K$")) |
        (qual == "note" & ic(valor, "^matK$|maturase K\\b(?!-like)")),
      ITS2 = ic(valor, "internal transcribed spacer (region )?2|\\bITS-? ?2\\b|internal transcribed spacers 1 and 2"),
      its1 = ic(valor, "internal transcribed spacer (region )?1|\\bITS-? ?1\\b"),
      ITS = ic(valor, "internal transcribed spacers? (1 and 2|,|region\\b(?! ?[12]))|\\bITS region\\b"),
      trnL = pt & ((gp & ic(valor, "^trnL(-UAA|\\(UAA\\)| \\(UAA\\))?$|^tRNA-Leu(\\s?\\(UAA\\))?$")) |
                     (qual == "note" & ic(valor, "trnL.{0,8}intron|trnL-UAA"))),
      trnLF = trnL | (pt & ic(valor, "trnL.{0,8}trnF|trnL-F"))
    ) |>
    group_by(acesso) |>
    summarise(across(all_of(c(MARC, EXTRA, "its1")), any), .groups = "drop") |>
    mutate(ITS = ITS | (ITS2 & its1)) |>
    select(-its1)
}

# trnL na sequência: o íntron trnL(UAA) está lá se houver o primer g (até 3 trocas)
# ou o h (até 4; Taberlet et al. 2007, alça P6), ou se o éxon 3' (primer e, Taberlet
# et al. 1991, até 4 trocas) vier depois de mais de 150 bases. Com só 2 trocas no g/h
# as samambaias davam falso negativo (o primer não é universal nelas).
PRIMER_G <- "GGGCAATCCTGAGCCAA"; PRIMER_H <- "CCATTGAGTCTCTGCACCTATC"
PRIMER_E <- "GGTTCAAGTCCCTCTATCCC"
rev_comp <- function(x) paste(rev(strsplit(chartr("ACGT", "TGCA", x), "")[[1]]), collapse = "")
pos_primer <- function(p, s, k) {
  map_int(aregexec(p, s, max.distance = list(all = k, cost = k, insertions = 0, deletions = 0,
                                            substitutions = k)), \(v) as.integer(v)[1])
}
tem_intron <- function(s) {
  ef <- pos_primer(PRIMER_E, s, 4); er <- pos_primer(rev_comp(PRIMER_E), s, 4)
  antes <- case_when(ef > 0 ~ ef - 1L, er > 0 ~ nchar(s) - (er + nchar(PRIMER_E) - 1L), TRUE ~ 0L)
  antes > 150 |
    pos_primer(PRIMER_G, s, 3) > 0 | pos_primer(rev_comp(PRIMER_G), s, 3) > 0 |
    pos_primer(PRIMER_H, s, 4) > 0 | pos_primer(rev_comp(PRIMER_H), s, 4) > 0
}
ncbi_fasta <- function(ids) {
  txt <- ncbi_post("efetch.fcgi", db = "nuccore", id = paste(ids, collapse = ","),
                   rettype = "fasta", retmode = "text") |> resp_body_string()
  p <- strsplit(txt, "(^|\n)>")[[1]]
  p <- p[nzchar(p)]
  tibble(acesso = sub("\\.\\d+$", "", str_extract(p, "^\\S+")),
         seq = toupper(gsub("\\s", "", sub("^[^\n]*\n", "", p))))
}

# Passada completa: em paralelo, no ritmo do NCBI (como em R/genbank.R) ----------

ncbi_req_form <- function(rota, ...) {
  corpo <- list(..., tool = projeto_slug(), api_key = Sys.getenv("NCBI_API_KEY"))
  if (nzchar(Sys.getenv("NCBI_EMAIL"))) corpo$email <- Sys.getenv("NCBI_EMAIL")
  req_base(paste0(EUTILS, rota)) |> req_throttle(rate = 8, realm = "eutils") |> req_body_form(!!!corpo)
}

# IDs de cada termo (até 5000; o resto é paginado por ncbi_ids); NULL = falha
ncbi_ids_lote <- function(termos, max_ativas = 8) {
  resps <- req_perform_parallel(
    map(termos, \(t) ncbi_req_form("esearch.fcgi", db = "nuccore", term = t, retmode = "json", retmax = 5000)),
    on_error = "continue", progress = FALSE, max_active = max_ativas)
  map2(resps, termos, function(r, t) tryCatch({
    if (inherits(r, "error")) stop(r)
    x <- resp_body_json(r)$esearchresult
    if (is.null(x$count)) stop("resposta sem count")
    if (as.integer(x$count) > 5000) ncbi_ids(t) else as.character(unlist(x$idlist))
  }, error = function(e) NULL))
}

ncbi_resumo_lote <- function(listas, max_ativas = 4) {
  resps <- req_perform_parallel(
    map(listas, \(l) ncbi_req_form("esummary.fcgi", db = "nuccore", id = paste(l, collapse = ","), retmode = "json")),
    on_error = "continue", progress = FALSE, max_active = max_ativas)
  map(resps, function(r) tryCatch({
    if (inherits(r, "error")) stop(r)
    le_resumo(resp_body_json(r)$result)
  }, error = function(e) NULL))
}
