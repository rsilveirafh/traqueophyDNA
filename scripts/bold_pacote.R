#!/usr/bin/env Rscript
# Refaz data/cache/bold_tracheophyta.csv pelo Data Package público do BOLD (Parquet,
# CC BY-SA 4.0), sem API: o BOLD responde 403 ao GitHub Actions, e o pipeline usa o
# último resumo salvo. Mesmo formato do resumo da API: nome, n_bold, n_bold_br, em
# registros (processid) com sequência.
#
# Uso (baixar antes o pacote novo): BOLD_PARQUET=/caminho/pacote.parquet Rscript scripts/bold_pacote.R

source("R/utils.R", encoding = "UTF-8")

PARQUET <- Sys.getenv("BOLD_PARQUET", "/home/ricardo/dados/bold/BOLD_Public.27-Nov-2026.parquet")
stopifnot(file.exists(PARQUET))

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
bold <- DBI::dbGetQuery(con, sprintf("
  SELECT species AS nome, COUNT(DISTINCT processid) AS n_bold,
         COUNT(DISTINCT processid) FILTER (\"country/ocean\" = 'Brazil') AS n_bold_br
  FROM read_parquet('%s')
  WHERE phylum = 'Tracheophyta' AND species IS NOT NULL AND species <> '' AND nuc_basecount > 0
  GROUP BY species ORDER BY species", PARQUET)) |>
  as_tibble()
DBI::dbDisconnect(con, shutdown = TRUE)
if (nrow(bold) < 100000) stop("pacote suspeito (", nrow(bold), " nomes)")
gravar_csv(bold, "data/cache/bold_tracheophyta.csv")
msg("BOLD (", basename(PARQUET), "): ", nrow(bold), " nomes; ", sum(bold$n_bold), " registros (",
    sum(bold$n_bold_br), " do Brasil)")
