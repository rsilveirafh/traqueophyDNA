# Passada completa por marcador no GenBank, plantas (ver notas/artigo-marcadores.md).
#
# 1. IDs (esearch) de cada espécie "com DNA": nomes AND FILTRO, sem teto.
# 2. esummary dos IDs únicos, em lotes de 200 (título, país, data de criação).
# 3. Marcador pelo título; plastomas parciais e íntron do trnK pela anotação (efetch ft); trnL
#    conferido na sequência (tem_intron).
# Retoma de onde parou: cada bloco fica em data/cache/marcadores/ (fora do git).
#
# Saídas: data/marcadores.csv (por espécie), data/marcadores_registros.csv.gz (acesso x espécie)
# Uso: Rscript scripts/marcadores.R
#      Rscript scripts/marcadores.R complemento   # só as "com DNA" que ainda não estão em
#        data/marcadores.csv, somadas às saídas (cache próprio, um por dia)
#      Rscript scripts/marcadores.R complemento lista.csv   # e mais as da coluna `especie`
#        (ex.: as que ganharam nomes buscados), refeitas

source("R/utils.R")
source("R/marcadores.R")

COMPLEMENTO <- "complemento" %in% commandArgs(TRUE)
LISTA <- setdiff(commandArgs(TRUE), "complemento")[1]
refazer <- if (is.na(LISTA)) character() else ler_csv(LISTA)$especie
PARCIAL <- if (COMPLEMENTO) file.path("data/cache/marcadores", paste0("compl_", hoje(), if (length(refazer)) paste0("_", substr(rlang::hash(refazer), 1, 6)))) else "data/cache/marcadores"
dir.create(PARCIAL, recursive = TRUE, showWarnings = FALSE)

# a lista fica congelada na 1ª execução (a Action semanal muda data/cobertura.csv)
arq_alvo <- file.path(PARCIAL, "_alvo.rds")
if (!file.exists(arq_alvo)) {
  ler_csv("data/cobertura.csv") |>
    filter(situacao == "com DNA") |>
    filter(!COMPLEMENTO | especie %in% refazer | !especie %in% ler_csv("data/marcadores.csv")$especie) |>
    select(grupo, familia, especie) |>
    left_join(select(ler_csv("data/genbank.csv"), especie, termo), by = "especie") |>
    # só no BOLD, ou táxon mais novo que a taxonomia baixada: busca pelo nome da lista
    mutate(termo = if_else(is.na(termo) | str_starts(termo, "texto:"),
                           paste0('("', especie, '"[Organism])'), termo)) |>
    saveRDS(arq_alvo)
}
alvo <- readRDS(arq_alvo)

progresso <- function(i, n, inicio, oque) {
  passado <- as.numeric(difftime(Sys.time(), inicio, units = "mins"))
  msg("  ", oque, " ", i, "/", n, " (", round(100 * i / n), "%), fim previsto ",
      format(Sys.time() + passado / i * (n - i) * 60, "%H:%M", tz = "America/Sao_Paulo"))
}

# Processa em blocos com cache; `f` devolve lista com NULL nas falhas. Tenta 3 vezes.
em_blocos <- function(itens, nome, tam, f) {
  blocos <- split(itens, ceiling(seq_along(itens) / tam))
  arqs <- file.path(PARCIAL, sprintf("%s_%05d.rds", nome, seq_along(blocos)))
  falta <- which(!file.exists(arqs))
  msg(nome, ": ", length(blocos), " blocos, ", length(falta), " a fazer")
  inicio <- Sys.time()
  for (k in seq_along(falta)) {
    b <- blocos[[falta[k]]]
    r <- f(b)
    for (t in 1:3) {
      nulos <- which(map_lgl(r, is.null))
      if (!length(nulos)) break
      msg("  ", length(nulos), " falha(s) no bloco ", falta[k], ", tentando de novo")
      Sys.sleep(20 * t)
      r[nulos] <- f(b[nulos])
    }
    if (any(map_lgl(r, is.null))) stop("NCBI falhou no bloco ", falta[k], " de ", nome, "; rode de novo para retomar")
    saveRDS(r, arqs[falta[k]])
    if (k %% 5 == 0 || k == length(falta)) progresso(k, length(falta), inicio, nome)
  }
  unname(unlist(map(arqs, readRDS), recursive = FALSE))
}

# 1. IDs ---------------------------------------------------------------------------

ids <- em_blocos(paste0(alvo$termo, " AND (", FILTRO, ")"), "ids", 200, \(b) ncbi_ids_lote(b))
pares <- tibble(especie = alvo$especie, uid = ids) |> unnest(uid)
msg("IDs: ", nrow(pares), " pares, ", n_distinct(pares$uid), " registros; espécies sem nenhum: ",
    nrow(alvo) - n_distinct(pares$especie))

# 2. Resumos ------------------------------------------------------------------------

uids <- sort(unique(pares$uid))
res <- em_blocos(unname(lotes(uids)), "resumo", 20, \(b) ncbi_resumo_lote(b)) |> bind_rows()
msg("Resumos: ", nrow(res), " (faltam ", length(setdiff(uids, res$uid)), ")")

# 3. Marcadores ---------------------------------------------------------------------

res <- bind_cols(res, classifica_titulo(res$titulo))
res$titulo_like <- ic(res$titulo, "(matK|maturase K|rbcL)-like")

# Plastoma completo: abaixo de 10 kb não é plastoma (EST cujo título cita um); de 10 a
# 100 kb vale a anotação (holoparasitas e mico-heterotróficas perderam rbcL, matK ou
# trnL); sem anotação (UNVERIFIED) ou acima disso, vale o título.
GENES_PLAST <- c("rbcL", "matK", "trnL", "trnLF")
res <- res |> mutate(completo = plastoma & !plast_parcial,
                     plast_curto = completo & slen >= 10000 & slen < 100000)
res[res$completo & res$slen < 10000, GENES_PLAST] <- FALSE
res <- res |> mutate(plastoma = plastoma & slen >= 10000 | plast_parcial, completo = completo & slen >= 10000)

seguro <- function(b, f) map(b, \(l) tryCatch(f(l), error = function(e) NULL))
parciais <- sort(unique(res$uid[(res$ver_ft | res$plast_curto) & res$slen <= 400000]))
if (length(parciais)) {
  anot <- em_blocos(unname(lotes(parciais, 50)), paste0("ft", substr(rlang::hash(parciais), 1, 6)), 5, \(b) seguro(b, ncbi_anotacoes)) |> bind_rows()
  gab <- classifica_anotacao(anot, distinct(res, acesso, genoma, titulo))
  res <- left_join(res, rename_with(gab, \(x) paste0("ft_", x), -acesso), by = "acesso")
  for (m in GENES_PLAST) {
    ft <- res[[paste0("ft_", m)]]
    res[[m]] <- if_else(res$plast_curto, coalesce(ft, res[[m]]), res[[m]] | (res$ver_ft & coalesce(ft, FALSE)))
  }
  res <- select(res, -starts_with("ft_"))
}

cand <- sort(unique(res$uid[res$trnLF & !res$plastoma & res$slen <= 10000]))
p6 <- em_blocos(unname(lotes(cand, 100)), "p6", 10, \(b) seguro(b, \(l) {
  f <- ncbi_fasta(l)
  if (nrow(f) < 0.95 * length(l)) stop("resposta incompleta")
  tibble(acesso = f$acesso, p6 = tem_intron(f$seq))
})) |> bind_rows()
res <- res |> left_join(distinct(p6, acesso, .keep_all = TRUE), by = "acesso") |>
  mutate(trnL_titulo = trnL, trnL = if_else(is.na(p6), trnL, p6)) # trnL = com o íntron

# 4. Saídas --------------------------------------------------------------------------

COLS <- c(MARC, EXTRA, "trnL_titulo")
# no complemento, as outras espécies ficam como estavam
grava <- function(x, arq) {
  if (COMPLEMENTO) {
    ant <- readr::read_csv(arq, show_col_types = FALSE, progress = FALSE, guess_max = Inf) |>
      filter(!especie %in% alvo$especie)
    x <- bind_rows(ant, x)
  }
  gravar_csv(x, arq)
}
reg <- pares |>
  inner_join(res, by = "uid") |>
  mutate(criado = as.Date(criado, "%Y/%m/%d"), pais = pais_resumo,
         brasil = str_detect(coalesce(pais, ""), "^Brazil"),
         algum = if_any(all_of(MARC)))
grava(reg |> filter(if_any(all_of(COLS))) |>
             select(especie, acesso, criado, pais, brasil, all_of(COLS), plastoma, slen) |>
             arrange(especie, acesso), "data/marcadores_registros.csv.gz")
grava(reg |> filter(titulo_like, !algum) |> select(especie, acesso, titulo),
           "validacao/marcadores/so_like.csv")

# ITS sem ITS2 no título e só o espaçador trnL-trnF: contam à parte, não em n_marcador
extra <- reg |> group_by(especie) |>
  summarise(across(all_of(setdiff(COLS, MARC)), sum, .names = "n_{.col}"), .groups = "drop")
reg <- filter(reg, algum)
por_sp <- reg |>
  group_by(especie) |>
  summarise(
    n_marcador = n(),
    across(all_of(MARC), sum, .names = "n_{.col}"),
    n_com_pais = sum(!is.na(pais)), n_br = sum(brasil),
    across(all_of(MARC), \(x) sum(x & brasil), .names = "n_br_{.col}"),
    n_plastoma = sum(completo),
    primeiro_marcador = min(criado, na.rm = TRUE),
    primeiro_br = if (any(brasil)) min(criado[brasil], na.rm = TRUE) else as.Date(NA),
    .groups = "drop")
out <- alvo |> select(grupo, familia, especie) |>
  left_join(por_sp, by = "especie") |>
  left_join(extra, by = "especie") |>
  mutate(across(starts_with("n_"), \(x) coalesce(x, 0L)), consultado_em = as.Date(hoje()))
grava(out, "data/marcadores.csv")

msg("Pronto: ", nrow(out), " espécies; sem nenhum dos 4 marcadores: ", sum(out$n_marcador == 0),
    "; com país: ", sum(!is.na(reg$pais)), " de ", nrow(reg), " registros")
print(as.data.frame(out |> group_by(grupo) |>
        summarise(especies = n(), across(c(n_marcador, all_of(paste0("n_", COLS))), \(x) sum(x > 0)),
                  com_br = sum(n_br > 0))))
