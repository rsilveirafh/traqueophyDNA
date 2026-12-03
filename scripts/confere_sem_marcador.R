# Espécies "com DNA" sem nenhum dos 4 marcadores: o que elas têm, e o que a busca perdeu?
#
# Para cada uma (n_tot_* zerados em data/marcadores.csv): todos os registros do GenBank,
# sem o FILTRO de marcador (até 500 por espécie), o título (classifica_titulo) e a anotação
# completa (efetch ft), que diz se há marcador que o título não mostra. Mais os locos do
# BOLD (Data Package). Cache em data/cache/sem_marcador (fora do git).
#
# Saídas: validacao/marcadores/sem_marcador.csv (por espécie) e
#         validacao/marcadores/sem_marcador_registros.csv.gz (registros que a anotação ou o
#         título dá como marcador, inclusive os parecidos, e os ITS genéricos)
# Uso (depois de scripts/marcadores_bold.R): Rscript scripts/confere_sem_marcador.R

source("R/utils.R")
source("R/marcadores.R")
source("R/wcvp.R")
TETO <- 500L
PARCIAL <- "data/cache/sem_marcador"
dir.create(PARCIAL, recursive = TRUE, showWarnings = FALSE)
guarda <- function(nome, f) {
  arq <- file.path(PARCIAL, paste0(nome, ".rds"))
  if (file.exists(arq)) return(readRDS(arq))
  r <- f(); saveRDS(r, arq); r
}
# lotes com até 3 tentativas; para se algum falhar
insiste <- function(itens, f, oque) {
  r <- vector("list", length(itens)); inicio <- Sys.time()
  for (i in seq_along(itens)) {
    for (t in 1:4) {
      x <- tryCatch(f(itens[[i]]), error = function(e) e)
      if (!inherits(x, "error")) break
      msg("  falha em ", oque, " ", i, ": ", conditionMessage(x)); Sys.sleep(10 * t)
    }
    if (inherits(x, "error")) stop(oque, " ", i, " falhou 4 vezes")
    r[[i]] <- x
    if (i %% 20 == 0) msg("  ", oque, " ", i, "/", length(itens), ", fim previsto ",
      format(Sys.time() + as.numeric(difftime(Sys.time(), inicio, units = "secs")) / i * (length(itens) - i), "%H:%M", tz = "America/Sao_Paulo"))
  }
  r
}

alvo <- guarda("alvo", \() ler_csv("data/marcadores.csv") |>
  filter(if_all(all_of(paste0("n_tot_", MARC)), \(x) x == 0)) |> select(grupo, familia, especie) |>
  semi_join(filter(ler_csv("data/cobertura.csv"), situacao == "com DNA"), by = "especie") |>
  left_join(select(ler_csv("data/cobertura.csv"), especie, categoria_ameaca, n_bold, n_genbank, n_sra), by = "especie") |>
  left_join(select(ler_csv("data/genbank.csv"), especie, termo), by = "especie") |>
  mutate(termo = if_else(is.na(termo) | str_starts(termo, "texto:"), paste0('("', especie, '"[Organism])'), termo)))
msg(nrow(alvo), " espécies com DNA e nenhum dos 4 marcadores")
# o cache pode ser de antes de uma correção: só as que seguem sem marcador
ainda <- ler_csv("data/marcadores.csv") |> filter(if_all(all_of(paste0("n_tot_", MARC)), \(x) x == 0)) |>
  semi_join(filter(ler_csv("data/cobertura.csv"), situacao == "com DNA"), by = "especie")

# 1. todos os IDs (até TETO por espécie)
ids <- guarda("ids", function() insiste(unname(lotes(seq_len(nrow(alvo)), 50)), function(k) {
  resps <- req_perform_parallel(
    map(alvo$termo[k], \(t) ncbi_req_form("esearch.fcgi", db = "nuccore", term = t, retmode = "json", retmax = TETO)),
    on_error = "stop", progress = FALSE, max_active = 8)
  map2_dfr(resps, alvo$especie[k], function(r, e) {
    x <- resp_body_json(r)$esearchresult
    if (is.null(x$count)) stop("resposta sem count")
    tibble(especie = e, total = as.integer(x$count), uid = list(as.character(unlist(x$idlist))))
  })
}, "ids") |> bind_rows())
pares <- ids |> select(especie, uid) |> unnest(uid)
uids <- sort(unique(pares$uid))
msg(length(uids), " registros; espécies acima do teto: ", sum(ids$total > TETO), "; sem nenhum: ", sum(ids$total == 0))

# 2. títulos e 3. anotação
res <- guarda("resumo", \() insiste(unname(lotes(uids)), ncbi_resumo, "resumo") |> bind_rows())
res <- distinct(res, uid, .keep_all = TRUE)
ver <- res$uid[res$slen <= 400000 & !ic(res$titulo, "microsatellite|whole genome shotgun|chromosome")]
anot <- guarda("anot", \() insiste(unname(lotes(sort(ver), 100)), ncbi_anotacoes, "anotação") |> bind_rows())
gab <- classifica_anotacao(anot, distinct(res, acesso, genoma, titulo)) |> rename_with(\(x) paste0("a_", x), -acesso)
tit <- classifica_titulo(res$titulo) |> rename_with(\(x) paste0("t_", x))
reg <- bind_cols(res, tit) |> left_join(gab, by = "acesso") |>
  mutate(across(starts_with("a_"), \(x) coalesce(x, FALSE)),
         # trnL de rpl32-trnL(UAG), ndhB-trnL(CAA), trnT-trnL e rps4 não é o do eDNA
         across(c(a_trnL, a_trnLF), \(x) x & !ic(titulo, "rpl32|ndhB|trnT|rps4|ycf2|ccsA")),
         # cópia de gene do plastídio no genoma mitocondrial não é marcador
         across(c(a_rbcL, a_matK, a_trnL), \(x) x & !ic(titulo, "mitochondri")),
         # trnL-trnF pelo título ou anotação: já conferido na sequência (sem o íntron)
         so_trnLF = (a_trnL | t_trnL) & !a_rbcL & !a_matK & !a_ITS2 & (t_trnLF | a_trnLF) & slen < 10000 & !t_plastoma,
         across(c(a_trnL, t_trnL), \(x) x & !so_trnLF),
         # holoparasitas: plastoma curto cujos genes a anotação não traz
         across(c(t_rbcL, t_matK, t_trnL), \(x) x & !(t_plastoma & slen < 100000)),
         a_algum = a_rbcL | a_matK | a_ITS2 | a_trnL, t_algum = t_rbcL | t_matK | t_ITS2 | t_trnL,
         like = ic(titulo, "(matK|maturase K|rbcL)-like"),
         trnlf = t_trnLF | a_trnLF | so_trnLF, its_g = t_ITS | a_ITS,
         tipo = case_when(
           ic(titulo, "microsatellite|simple sequence repeat|SSR") ~ "microssatélite",
           ic(titulo, "whole genome shotgun|chromosome|genome assembly|scaffold|contig") ~ "genoma",
           ic(titulo, "mRNA|EST|cDNA|TSA") & !ic(titulo, "gene,") ~ "mRNA ou transcrito",
           ic(titulo, "external transcribed spacer|\\bETS\\b") ~ "ETS",
           ic(titulo, "internal transcribed|5\\.8S|\\bITS") ~ "ITS1 ou 5.8S",
           ic(titulo, "18S|26S|28S|25S|small subunit ribosomal RNA|large subunit ribosomal RNA") ~ "rDNA 18S/26S",
           ic(titulo, "mitochondri") ~ "mitocondrial",
           genoma %in% c("chloroplast", "plastid") | ic(titulo, "chloroplast|plastid") ~ "outro plastidial",
           TRUE ~ "outro nuclear"))
# ITS genérico: há ITS2 se sobram 215+ bases depois do motivo conservado do 5.8S
# (~65 até o fim do 5.8S e 150 de ITS2); indicação, não regra do painel
its <- reg$uid[reg$its_g & reg$slen <= 10000 & !reg$a_ITS2 & !reg$t_ITS2]
fas <- guarda("fasta_its", \() insiste(unname(lotes(its, 100)), ncbi_fasta, "ITS") |> bind_rows())
MOT <- "GAATTGCAGAATCC"
reg$its2_seq <- reg$acesso %in% fas$acesso[map_lgl(fas$seq, function(s) {
  f <- pos_primer(MOT, s, 2); r <- pos_primer(rev_comp(MOT), s, 2)
  (f > 0 && nchar(s) - f >= 215) || (r > 0 && r >= 215)
})]
todos <- inner_join(pares, reg, by = "uid")
gravar_csv(todos |> filter(a_algum | t_algum | like | its_g) |>
             select(especie, acesso, titulo, slen, criado, pais = pais_resumo, starts_with("a_"), starts_with("t_"), like, its2_seq),
           "validacao/marcadores/sem_marcador_registros.csv.gz")

# 4. BOLD (marcador aqui = o acesso está no GenBank sob outra espécie da lista, que fica com ele)
con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
esp <- soma_wcvp(ler_csv("data/especies.csv"), ler_csv("data/wcvp.csv"))
nomes <- esp |> select(especie, nome = sinonimos) |> separate_longer_delim(nome, ";") |> filter(!is.na(nome)) |>
  bind_rows(transmute(esp, especie, nome = especie)) |> distinct()
dup <- nomes |> count(nome) |> filter(n > 1) |> pull(nome)
duckdb::duckdb_register(con, "n", filter(nomes, especie %in% alvo$especie, nome == especie | !nome %in% dup))
bold <- DBI::dbGetQuery(con, sprintf("SELECT n.especie, b.marker_code AS m, count(*) AS k, max(b.nuc_basecount) AS bases
  FROM read_parquet('%s') b JOIN n ON b.species = n.nome WHERE b.phylum = 'Tracheophyta' AND b.nuc_basecount > 0
  GROUP BY 1, 2", Sys.getenv("BOLD_PARQUET", "/home/ricardo/dados/bold/BOLD_Public.27-Nov-2026.parquet"))) |> as_tibble()
DBI::dbDisconnect(con, shutdown = TRUE)

out <- alvo |> select(grupo, familia, especie, categoria_ameaca, n_bold, n_genbank, n_sra) |>
  left_join(select(ids, especie, total_genbank = total), by = "especie") |>
  left_join(todos |> summarise(lidos = n(), anotado = sum(a_algum), titulo_marcador = sum(t_algum), like = sum(like),
                               trnlf = sum(trnlf), its_g = sum(its_g), its_com_its2 = sum(its2_seq),
                               tipos = paste(names(sort(table(tipo), decreasing = TRUE)), collapse = "; "), .by = especie), by = "especie") |>
  left_join(bold |> summarise(bold_locos = paste(sort(m), collapse = "; "), .by = especie), by = "especie") |>
  mutate(across(c(lidos, anotado, titulo_marcador, like, trnlf, its_g, its_com_its2), \(x) coalesce(x, 0L)),
         motivo = case_when(like > 0 ~ "só matK-like ou rbcL-like", anotado > 0 ~ "marcador na anotação (conferir)",
                            titulo_marcador > 0 ~ "marcador no título (conferir)", its_com_its2 > 0 ~ "ITS genérico, com o ITS2 na sequência", its_g > 0 ~ "ITS genérico, sem o ITS2 na sequência",
                            trnlf > 0 ~ "só o espaçador trnL-trnF",
                            lidos > 0 ~ "só outros locos", str_detect(coalesce(bold_locos, ""), "ITS2|matK|rbcL|trnL") ~ "só BOLD, e o GenBank dá a sequência a outra espécie",
                            !is.na(bold_locos) ~ "só BOLD, outros locos", TRUE ~ "nenhum registro achado"))
out <- semi_join(out, ainda, by = "especie")
gravar_csv(out, "validacao/marcadores/sem_marcador.csv")
print(as.data.frame(count(out, motivo, sort = TRUE)))
print(as.data.frame(count(filter(out, motivo == "só outros locos"), tipos, sort = TRUE) |> head(15)))
