# BOLD na contagem por marcador, plantas (ver notas/artigo-marcadores.md).
#
# Fonte: Data Package público do BOLD em Parquet (CC BY-SA 4.0), filtrado
# localmente com DuckDB; nada de API. Arquivo fora do repositório: BOLD_PARQUET
# ou o padrão abaixo.
#
# Casamento: espécie do BOLD (campo `species`) = nome da lista ou sinônimo do
# painel (soma_wcvp), só pelo nome (as classes do BOLD não seguem as da Flora e
# Funga). Sinônimo de mais de uma espécie fica de fora.
# Sequência com acesso que já está no GenBank (data/marcadores_registros.csv.gz)
# conta uma vez só; o país do BOLD completa o do GenBank quando ele não tem país.
# O ITS do BOLD (conjunto) conta como ITS2 só a partir de 450 bases; trnL-F conta
# como trnLF; trnL e cp-trnL-intron contam como trnL.
#
# Uso (depois de scripts/marcadores.R): Rscript scripts/marcadores_bold.R

source("R/utils.R")
source("R/marcadores.R")
source("R/wcvp.R")

PARQUET <- Sys.getenv("BOLD_PARQUET", "/home/ricardo/dados/bold/BOLD_Public.27-Nov-2026.parquet")
stopifnot(file.exists(PARQUET))
PACOTE <- sub("\\.parquet$", "", basename(PARQUET))
DE_PARA <- c(rbcL = "rbcL", rbcLa = "rbcL", matK = "matK", `matK-trnK` = "matK", ITS2 = "ITS2",
             ITS = "ITS", `trnL-F` = "trnLF", trnL = "trnL", `cp-trnL-intron` = "trnL")

# mesmos nomes do painel (sem homônimos nem nomes que a Flora e Funga dá a outra espécie)
esp <- soma_wcvp(ler_csv("data/especies.csv"), ler_csv("data/wcvp.csv"))
nomes <- esp |> select(especie, nome = sinonimos) |>
  separate_longer_delim(nome, ";") |>
  filter(!is.na(nome)) |>
  bind_rows(transmute(esp, especie, nome = especie)) |>
  distinct(especie, nome)
ambiguos <- nomes |> count(nome) |> filter(n > 1) |> pull(nome)
msg(nrow(nomes), " nomes; sinônimos de mais de uma espécie, ignorados: ", length(ambiguos))
nomes <- filter(nomes, nome == especie | !nome %in% ambiguos)

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
duckdb::duckdb_register(con, "nomes", nomes)
duckdb::duckdb_register(con, "marcs", tibble(marker_code = names(DE_PARA), marcador = unname(DE_PARA)))
msg("BOLD: lendo ", basename(PARQUET))
bold <- DBI::dbGetQuery(con, sprintf("
  SELECT n.especie, b.processid, NULLIF(b.insdc_acs, '') AS acesso, b.species AS nome_bold,
         m.marcador, b.marker_code, b.nuc_basecount AS bases, b.\"country/ocean\" AS pais,
         b.sequence_upload_date AS enviado
  FROM read_parquet('%s') b
  JOIN nomes n ON b.species = n.nome
  JOIN marcs m ON b.marker_code = m.marker_code
  WHERE b.phylum = 'Tracheophyta' AND b.nuc_basecount > 0", PARQUET)) |>
  as_tibble() |>
  mutate(brasil = coalesce(pais == "Brazil", FALSE), enviado = as.Date(enviado),
         acesso = sub("\\.\\d+$", "", acesso))
DBI::dbDisconnect(con, shutdown = TRUE)
msg("BOLD: ", nrow(bold), " sequências de ", n_distinct(bold$especie), " espécies")

gb <- read_csv("data/marcadores_registros.csv.gz", show_col_types = FALSE, guess_max = 1e6)
bold <- bold |> mutate(
  no_genbank = !is.na(acesso) & acesso %in% gb$acesso,
  rbcL = marcador == "rbcL", matK = marcador == "matK",
  ITS2 = marcador == "ITS2" | (marcador == "ITS" & bases >= 450),
  trnL = marcador == "trnL", algum = rbcL | matK | ITS2 | trnL)
gravar_csv(bold |> select(especie, processid, acesso, nome_bold, marker_code, bases, all_of(MARC),
                          pais, brasil, enviado, no_genbank), "data/marcadores_bold_registros.csv.gz")

br_bold <- bold |> filter(no_genbank, brasil) |> distinct(acesso) |> pull(acesso)
gb <- gb |> mutate(brasil_tot = brasil | acesso %in% br_bold)
so_bold <- filter(bold, !no_genbank, algum) |> mutate(brasil_tot = brasil)

tot <- bind_rows(select(gb, especie, brasil_tot, all_of(MARC)),
                 select(so_bold, especie, brasil_tot, all_of(MARC))) |>
  group_by(especie) |>
  summarise(across(all_of(MARC), list(n = \(x) sum(x), br = \(x) sum(x & brasil_tot)),
                   .names = "{.fn}_{.col}"), .groups = "drop") |>
  rename_with(\(x) sub("^br_", "n_tot_br_", sub("^n_", "n_tot_", x)), -especie)

m <- ler_csv("data/marcadores.csv") |>
  select(-any_of(c("n_bold", "n_so_bold", "bold_pacote")), -starts_with("n_tot_"))
# o BOLD casa nome de espécie que o painel dá como "sem DNA"? conferir à parte
fora <- setdiff(bold$especie[bold$algum], m$especie)
msg("Espécies com sequência no BOLD fora das 'com DNA' do painel: ", length(fora),
    if (length(fora)) paste0(" (", paste(head(fora, 8), collapse = ", "), ")"))
gravar_csv(bold |> filter(algum, especie %in% fora) |>
             left_join(select(esp, especie, sinonimos_ffb), by = "especie") |>
             mutate(nome_ok = nome_bold == especie |
                      map2_lgl(nome_bold, sinonimos_ffb, \(n, s) n %in% strsplit(coalesce(s, ""), ";")[[1]])) |>
             group_by(especie) |>
             summarise(nomes_bold = paste(unique(nome_bold), collapse = "; "), nome_ok = any(nome_ok),
                       across(all_of(MARC), list(n = \(x) sum(x), br = \(x) sum(x & brasil)), .names = "{.fn}_{.col}"),
                       .groups = "drop"),
           "validacao/marcadores/bold_fora_do_painel.csv")

out <- m |>
  left_join(bold |> filter(algum) |> group_by(especie) |>
              summarise(n_bold = n(), n_so_bold = sum(!no_genbank), .groups = "drop"), by = "especie") |>
  left_join(tot, by = "especie") |>
  mutate(across(c(n_bold, n_so_bold, starts_with("n_tot_")), \(x) coalesce(x, 0L)), bold_pacote = PACOTE)
gravar_csv(out, "data/marcadores.csv")

msg("Sequências só no BOLD: ", nrow(so_bold), "; acessos do GenBank que ganharam o Brasil pelo BOLD: ",
    sum(gb$brasil_tot & !gb$brasil))
print(as.data.frame(out |>
        mutate(algum = if_any(all_of(paste0("n_tot_", MARC)), \(x) x > 0),
               algum_br = if_any(all_of(paste0("n_tot_br_", MARC)), \(x) x > 0)) |>
        group_by(grupo) |>
        summarise(especies = n(), across(all_of(paste0("n_tot_", MARC)), \(x) sum(x > 0)),
                  algum = sum(algum), algum_br = sum(algum_br))))
