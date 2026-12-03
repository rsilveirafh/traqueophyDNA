#!/usr/bin/env Rscript
# Sorteia 100 ameaçadas (espécie listada na Portaria MMA 1.783/2026) "sem DNA" para a
# checagem independente do artigo, proporcional à categoria, mais todas as ameaçadas
# "a verificar". Semente fixa.
#
# Uso: Rscript scripts/amostra_ameacadas.R && Rscript scripts/confere_amostra.R validacao/ameacadas
# Saída: validacao/ameacadas/amostra.csv

source("R/utils.R", encoding = "UTF-8")
source("R/wcvp.R", encoding = "UTF-8")

N <- 100
cob <- ler_csv("data/cobertura.csv", col_types = cols(.default = col_character()))
sin <- soma_wcvp(ler_csv("data/especies.csv"), ler_csv("data/wcvp.csv")) |> select(especie, sinonimos)
pop <- cob |>
  filter(categoria_ameaca %in% c("CR", "CR (PE)", "EN", "VU"), situacao != "com DNA") |>
  mutate(cat = substr(categoria_ameaca, 1, 2)) |>
  left_join(sin, by = "especie")
print(count(pop, situacao, categoria_ameaca))
sem <- filter(pop, situacao == "sem DNA")
cotas <- count(sem, cat) |> mutate(q = N * n / sum(n), k = floor(q))
resto <- order(cotas$q - cotas$k, decreasing = TRUE)[seq_len(N - sum(cotas$k))]
cotas$k[resto] <- cotas$k[resto] + 1
set.seed(20261203)
am <- purrr::map2(cotas$cat, cotas$k, \(c, k) slice_sample(filter(sem, cat == c), n = k)) |>
  bind_rows() |>
  bind_rows(filter(pop, situacao == "a verificar")) |>
  arrange(desc(situacao), cat, especie) |>
  transmute(id = sprintf("A%03d", row_number()), grupo, familia, especie, autoria, categoria_ameaca,
            situacao_painel = situacao, observacao,
            sinonimos_buscados = gsub(";", ", ", coalesce(sinonimos, "")), n_bold, n_genbank, id_ffb)
gravar_csv(am, "validacao/ameacadas/amostra.csv")
print(count(am, situacao_painel, categoria_ameaca))
