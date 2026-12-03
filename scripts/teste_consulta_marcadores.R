# Teste da consulta por marcador nas plantas (artigo conjunto; ver
# notas/artigo-marcadores.md). Mesmo desenho do teste dos animais
# (../tetrapoDNA/scripts/teste_consulta_marcadores.R).
#
# Gabarito: para uma amostra de ~50 espécies "com DNA", TODOS os registros do
# nuccore (termo de nomes + sinônimos do painel) com a anotação completa
# (feature table). O trnL ainda é conferido na sequência: o íntron trnL(UAA) é
# reconhecido pelo primer g, h ou e (tem_intron() em R/marcadores.R).
#
# Uso: Rscript scripts/teste_consulta_marcadores.R
# Saídas em validacao/marcadores/ (cache das respostas em cache/, fora do git).

source("R/utils.R")
source("R/marcadores.R")
# 1ª amostra (semente padrão): onde as expressões foram ajustadas. A 2ª
# (SEMENTE=20261203) é o teste independente, em validacao/marcadores/amostra2/.
SEMENTE <- as.integer(Sys.getenv("SEMENTE", "20261202"))
set.seed(SEMENTE)

DIR <- if (SEMENTE == 20261202) "validacao/marcadores" else "validacao/marcadores/amostra2"
CACHE <- file.path(DIR, "cache")
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
TETO_GABARITO <- 3000
TODOS <- c(MARC, EXTRA)

com_cache <- function(nome, f) {
  arq <- file.path(CACHE, paste0(nome, ".rds"))
  if (file.exists(arq)) return(readRDS(arq))
  x <- f(); saveRDS(x, arq); x
}

# Amostra ------------------------------------------------------------------------

amostra_arq <- file.path(DIR, "amostra.csv")
if (file.exists(amostra_arq)) {
  amostra <- ler_csv(amostra_arq)
} else {
  amostra <- ler_csv("data/cobertura.csv") |>
    filter(situacao == "com DNA", n_genbank > 0, n_genbank <= TETO_GABARITO) |>
    filter(SEMENTE == 20261202 | !especie %in% ler_csv("validacao/marcadores/amostra.csv")$especie) |>
    mutate(faixa = cut(n_genbank, c(0, 5, 20, 200, TETO_GABARITO),
                       labels = c("1-5", "6-20", "21-200", "201-3000"))) |>
    group_by(grupo, faixa) |>
    group_modify(\(d, k) slice_sample(d, n = switch(k$grupo, angiospermas = 8, gimnospermas = 2, 4))) |>
    ungroup() |>
    left_join(select(ler_csv("data/genbank.csv"), especie, termo), by = "especie") |>
    select(grupo, familia, especie, categoria_ameaca, n_genbank, faixa, termo)
  gravar_csv(amostra, amostra_arq)
}
msg("Amostra: ", nrow(amostra), " espécies, ", sum(amostra$n_genbank), " registros no painel")

# Coleta -------------------------------------------------------------------------

coleta_sp <- function(sp, termo) {
  slug <- str_replace_all(sp, "[ /]", "_")
  ids_todos <- com_cache(paste0(slug, "_ids"), \() ncbi_ids(termo))
  # filtro no nome do cache: se o FILTRO mudar, refaz só esta consulta
  ids_filtro <- com_cache(paste0(slug, "_idsf_", substr(rlang::hash(FILTRO), 1, 6)),
                          \() ncbi_ids(paste0(termo, " AND (", FILTRO, ")")))
  resumo <- com_cache(paste0(slug, "_resumo"), \() ncbi_resumo(ids_todos))
  pequenos <- resumo$uid[resumo$slen <= 300000]
  anot <- com_cache(paste0(slug, "_ft"), \() if (length(pequenos)) ncbi_anotacoes(pequenos) else tibble())
  gab <- if (nrow(anot)) classifica_anotacao(anot, resumo) else tibble(acesso = character())
  cand <- resumo |> filter(slen <= 10000, ic(titulo, "trnL|tRNA-Leu|tRNA-Phe|trnF")) |> pull(uid)
  p6 <- com_cache(paste0(slug, "_intron"), function() {
    if (!length(cand)) return(tibble(acesso = character(), p6 = logical()))
    f <- map_dfr(lotes(cand, 100), ncbi_fasta)
    tibble(acesso = f$acesso, p6 = tem_intron(f$seq))
  })
  resumo |>
    mutate(especie = sp, na_consulta = uid %in% ids_filtro, anotado = uid %in% pequenos) |>
    bind_cols(rename_with(classifica_titulo(resumo$titulo), \(x) paste0("tit_", x))) |>
    left_join(rename_with(gab, \(x) paste0("gab_", x), -acesso), by = "acesso") |>
    left_join(p6, by = "acesso")
}
registros <- map_dfr(seq_len(nrow(amostra)), function(i) {
  msg(i, "/", nrow(amostra), " ", amostra$especie[i])
  coleta_sp(amostra$especie[i], amostra$termo[i])
})

pais_gb <- com_cache("pais_gb300", function() {
  u <- sample(registros$uid[registros$slen <= 100000], 300)
  map_dfr(lotes(u, 100), function(l) {
    txt <- ncbi_post("efetch.fcgi", db = "nuccore", id = paste(l, collapse = ","),
                     rettype = "gb", retmode = "text") |> resp_body_string()
    recs <- strsplit(txt, "\n//\n", fixed = TRUE)[[1]]
    recs <- recs[str_detect(recs, "ACCESSION")]
    tibble(acesso = str_match(recs, "\nACCESSION\\s+(\\S+)")[, 2],
           pais_ft = str_match(recs, '/(?:country|geo_loc_name)="([^"]*)"')[, 2])
  })
})
registros <- left_join(registros, pais_gb, by = "acesso")

# Gabarito = anotação OU título; método = está na consulta E o título classifica
# (plastoma parcial: vale a anotação, como na passada completa).
for (m in TODOS) {
  g <- coalesce(registros[[paste0("gab_", m)]], FALSE)
  t <- registros[[paste0("tit_", m)]]
  ver <- g | t
  # "-like" (UNVERIFIED) não conta, como nos animais
  if (m %in% c("rbcL", "matK")) ver <- ver & (t | !ic(registros$titulo, "(matK|maturase K|rbcL)-like"))
  # trnL: a anotação não separa UAA de CAA e UAG; vale a sequência (tem_intron)
  if (m == "trnL") ver <- if_else(is.na(registros$p6), ver & registros$tit_plastoma, registros$p6)
  if (m == "trnLF") ver <- t | coalesce(registros$p6, FALSE)
  registros[[paste0("ver_", m)]] <- ver
  registros[[paste0("met_", m)]] <- registros$na_consulta & (t | (registros$tit_ver_ft & g))
  registros[[paste0("so_anot_", m)]] <- g & !t
  registros[[paste0("so_tit_", m)]] <- if (m == "trnL") t & !ver else t & !g & registros$anotado
}
gravar_csv(registros |> select(-starts_with("so_")), file.path(DIR, "registros.csv"))

# Relatório ----------------------------------------------------------------------

longo <- registros |>
  select(especie, uid, acesso, titulo, slen, na_consulta, tit_plastoma,
         starts_with("ver_"), starts_with("met_"), starts_with("so_anot_"), starts_with("so_tit_")) |>
  rename_with(\(x) sub("^so_(anot|tit)_", "so\\1_", x)) |>
  pivot_longer(matches("^(ver|met|soanot|sotit)_"), names_to = c(".value", "marcador"), names_sep = "_")

cat("\n== Registro a registro ==\n")
print(longo |> group_by(marcador) |>
        summarise(verdadeiros = sum(ver), achados = sum(ver & met),
                  perd_consulta = sum(ver & !na_consulta), perd_titulo = sum(ver & na_consulta & !met),
                  so_titulo = sum(sotit), .groups = "drop"))
cat("\n== Espécie tem o marcador? ==\n")
print(longo |> group_by(especie, marcador) |> summarise(v = sum(ver), m = sum(met), .groups = "drop") |>
        group_by(marcador) |>
        summarise(com_ver = sum(v > 0), com_met = sum(m > 0), perdidas = sum(v > 0 & m == 0)))

perdidos <- longo |> filter(ver & !met) |> distinct(especie, acesso, marcador, na_consulta, slen, titulo)
gravar_csv(perdidos, file.path(DIR, "perdidos.csv"))
so_tit <- longo |> filter(sotit) |> distinct(especie, acesso, marcador, slen, titulo)
gravar_csv(so_tit, file.path(DIR, "so_titulo.csv"))
gravar_csv(registros |> filter(na_consulta, !if_any(all_of(paste0("ver_", TODOS)))) |>
             select(especie, acesso, slen, titulo), file.path(DIR, "consulta_sem_marcador.csv"))

cat("\n== trnL: título × sequência (tem_intron), registros com menos de 10 kb ==\n")
print(registros |> filter(!is.na(p6)) |> count(tit_trnL, tit_trnLF, p6))
gravar_csv(registros |> filter(!is.na(p6), p6 != tit_trnL) |>
             select(especie, acesso, slen, p6, tit_trnL, tit_trnLF, gab_trnL, titulo), file.path(DIR, "trnL_sequencia.csv"))

cat("\n== País ==\n")
print(registros |> filter(acesso %in% pais_gb$acesso) |>
        summarise(conferidos = n(), com_pais_resumo = sum(!is.na(pais_resumo)), com_pais_completo = sum(!is.na(pais_ft)),
                  br_resumo = sum(str_detect(coalesce(pais_resumo, ""), "^Brazil")),
                  br_completo = sum(str_detect(coalesce(pais_ft, ""), "^Brazil")),
                  discordam = sum(str_detect(coalesce(pais_resumo, ""), "^Brazil") != str_detect(coalesce(pais_ft, ""), "^Brazil"))))
cat("\n== Plastomas ==\n")
print(registros |> filter(tit_plastoma) |> count(tit_plast_parcial, gab_rbcL, gab_matK, gab_trnL))
cat("\nRegistros: ", nrow(registros), "; com país: ", sum(!is.na(registros$pais_resumo)), "\n")
