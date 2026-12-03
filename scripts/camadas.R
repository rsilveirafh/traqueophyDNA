# As três camadas do artigo (ver notas/artigo-marcadores.md): 1. qualquer DNA; 2. algum
# dos 4 marcadores; 3. marcador de amostra do Brasil. Ameaçadas: Portaria MMA
# 1.783/2026, CR/EN/VU, com as possivelmente extintas, "CR (PE)", nas CR; as que só entram
# por infraespecífico, "(infra)", à parte.
# Uso (depois de marcadores.R e marcadores_bold.R): Rscript scripts/camadas.R
# Saída: validacao/marcadores/camadas.csv e ameacadas.csv

source("R/utils.R")
MARC <- c("rbcL", "matK", "ITS2", "trnL")
m <- ler_csv("data/marcadores.csv")
# fora da passada do GenBank ("sem DNA" em 2026-11-29), mas com sequência no Data Package do
# BOLD: entram com os marcadores do BOLD. As "a verificar" seguem assim.
fora <- ler_csv("validacao/marcadores/bold_fora_do_painel.csv") |> filter(nome_ok) |>
  semi_join(filter(ler_csv("data/cobertura.csv"), situacao != "a verificar"), by = "especie")
msg("Só com o BOLD (fora da passada do GenBank): ", nrow(fora))
m <- bind_rows(m, fora |> select(-nome_ok, -nomes_bold) |>
                 rename_with(\(v) sub("^br_", "n_tot_br_", sub("^n_", "n_tot_", v)), -especie))
x <- ler_csv("data/cobertura.csv") |>
  select(grupo, familia, especie, categoria_ameaca, endemica_br, situacao, n_genbank_texto) |>
  left_join(select(m, especie, starts_with("n_tot_")), by = "especie") |>
  mutate(across(starts_with("n_tot_"), \(v) coalesce(v, 0L)),
         nova = situacao == "com DNA" & !especie %in% m$especie, # ganhou DNA depois da passada
         ameacada = str_detect(coalesce(categoria_ameaca, ""), "^(CR|EN|VU)"),
         nivel = case_when(!ameacada ~ NA, str_detect(categoria_ameaca, fixed("(infra)")) ~ "só infra", TRUE ~ "espécie"),
         c1 = situacao == "com DNA" | especie %in% fora$especie, duvida = situacao == "a verificar",
         c2 = if_any(all_of(paste0("n_tot_", MARC)), \(v) v > 0),
         c3 = if_any(all_of(paste0("n_tot_br_", MARC)), \(v) v > 0))
if (any(x$nova)) msg("Com DNA depois da passada: ", sum(x$nova))

camadas <- function(d, rotulo) tibble(
  recorte = rotulo, especies = nrow(d), a_verificar = sum(d$duvida),
  c1 = 100 * mean(d$c1), c2 = 100 * mean(d$c2), c3 = 100 * mean(d$c3),
  !!!setNames(map(MARC, \(k) 100 * mean(d[[paste0("n_tot_", k)]] > 0)), MARC),
  c1_melhor = 100 * mean(d$c1 | d$duvida))
am <- filter(x, nivel == "espécie")
tab <- bind_rows(
  camadas(x, "todas"), map_dfr(split(x, ~grupo), \(d) camadas(d, d$grupo[1])),
  camadas(filter(x, !ameacada), "não ameaçadas"), camadas(filter(x, ameacada), "ameaçadas, todas"),
  camadas(am, "ameaçadas, espécie listada"),
  map_dfr(split(am, ~grupo), \(d) camadas(d, paste0("ameaçadas: ", d$grupo[1]))),
  map_dfr(split(am, substr(am$categoria_ameaca, 1, 2)), \(d) camadas(d, paste0("ameaçadas: ", substr(d$categoria_ameaca[1], 1, 2)))),
  camadas(filter(x, nivel == "só infra"), "ameaçadas, só infra"),
  camadas(filter(x, endemica_br), "endêmicas"), camadas(filter(x, !endemica_br), "não endêmicas")
) |> mutate(across(where(is.double), \(v) round(v, 1)))
print(as.data.frame(tab))
gravar_csv(tab, "validacao/marcadores/camadas.csv")
gravar_csv(filter(x, ameacada) |> select(-nova, -starts_with("n_tot_br")), "validacao/marcadores/ameacadas.csv")
