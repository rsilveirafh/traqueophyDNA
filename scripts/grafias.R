#!/usr/bin/env Rscript
# Espécies fora das "com DNA" que podem estar no GenBank ou no BOLD com outra grafia
# (hífen, terminação do epíteto, uma letra): a busca do painel é pelo nome exato.
# (Validação de 2026-12-03: Pitcairnia burlemarxii = "Pitcairnia burle-marxii" no NCBI.)
#
# Candidato: nome do NCBI (taxdump) ou do BOLD no mesmo gênero de um nome buscado, que
# não é nome de nenhuma espécie da lista e cujo epíteto é igual sem hífen, ou tem a
# mesma raiz (terminação), ou 1 letra de diferença (6+ letras). Precisa ser julgado: o
# nome pode ser de outra espécie. Saída: validacao/grafias.csv (só os com registro).
#
# Modo com_dna: o mesmo nas espécies "com DNA" (marcador depositado sob outra grafia).
# Só entra candidato com registro de marcador, de táxon do NCBI que a busca ainda não pega,
# e que no WCVP não é nome de outra espécie (coluna wcvp; NA = nome que o WCVP não tem).
# WCVP pelo zip em WCVP_ZIP. Saída: validacao/grafias_com_dna.csv.
#
# Uso: Rscript scripts/grafias.R [com_dna] [pasta com names.dmp e nodes.dmp]

for (f in c("utils", "wcvp", "taxdump", "genbank")) source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
COM_DNA <- "com_dna" %in% commandArgs(TRUE)
pasta <- setdiff(commandArgs(TRUE), "com_dna")[1]
if (is.na(pasta)) {
  pasta <- file.path(tempdir(), "taxdump"); dir.create(pasta, showWarnings = FALSE)
}
if (!file.exists(file.path(pasta, "names.dmp"))) {
  tgz <- file.path(pasta, "taxdump.tar.gz")
  req_base(TAXDUMP_URL) |> req_timeout(1200) |> req_perform(path = tgz)
  utils::untar(tgz, files = c("names.dmp", "nodes.dmp"), exdir = pasta)
}
plantas <- subarvore(ler_dmp(file.path(pasta, "nodes.dmp"), c(1, 3), c("tax_id", "pai")), VIRIDIPLANTAE)
nm <- ler_dmp(file.path(pasta, "names.dmp"), c(1, 3, 7), c("tax_id", "nome", "classe")) |>
  filter(classe %in% CLASSES_NCBI, as.integer(tax_id) %in% plantas)
msg(nrow(nm), " nomes de Viridiplantae no NCBI")

esp <- soma_wcvp(ler_csv("data/especies.csv"), ler_csv("data/wcvp.csv", col_types = cols(.default = col_character())))
nomes <- esp |> transmute(especie, nome = map2(especie, sinonimos, ~ unique(c(.x, if (!is.na(.y)) strsplit(.y, ";")[[1]])))) |> unnest(nome)
wc <- ler_csv("data/wcvp.csv", col_types = cols(.default = col_character()))
da_lista <- unique(c(nomes$nome, unlist(strsplit(na.omit(c(wc$sinonimos_wcvp, esp$sinonimos_lista)), ";"))))

cob <- ler_csv("data/cobertura.csv", col_types = cols(.default = col_character()))
alvo <- filter(cob, (situacao == "com DNA") == COM_DNA) |> select(especie, situacao, categoria_ameaca)
busc <- inner_join(nomes, alvo, by = "especie") |>
  mutate(g = word(nome, 1), e = word(nome, 2)) |>
  filter(str_count(nome, " ") == 1, str_detect(e, "^[a-z-]+$")) |>
  distinct(especie, situacao, categoria_ameaca, nome, g, e)
bold <- ler_csv("data/cache/bold_tracheophyta.csv")
fontes <- bind_rows(distinct(nm, nome) |> mutate(fonte = "NCBI"), transmute(bold, nome, fonte = "BOLD")) |>
  mutate(bi = str_extract(nome, "^[A-Z][a-z-]+ [a-z-]+"), g = word(bi, 1), e2 = word(bi, 2)) |>
  filter(!is.na(bi), nchar(e2) > 2, !str_detect(nome, " (sp|cf|aff|nr|x)\\.? ?"), g %in% busc$g, !bi %in% da_lista) |>
  distinct(fonte, g, e2, bi)
par <- inner_join(busc, fontes, by = "g", relationship = "many-to-many") |>
  mutate(sh = str_remove_all(e, "-") == str_remove_all(e2, "-"),
         raiz = raiz_epiteto(e) == raiz_epiteto(e2)) |>
  filter(sh | raiz | (nchar(e) >= 6 & abs(nchar(e) - nchar(e2)) <= 1 & substr(e, 1, 2) == substr(e2, 1, 2)))
d <- map2_int(par$e, par$e2, ~ as.integer(utils::adist(.x, .y)))
par <- par |> mutate(d = d) |> filter(sh | raiz | d <= 1) |>
  mutate(tipo = case_when(sh ~ "hífen", raiz ~ "terminação", TRUE ~ "1 letra"))
if (COM_DNA) {
  source("R/marcadores.R", encoding = "UTF-8")
  # táxons do NCBI que a busca da espécie já pega
  ja <- busc |> distinct(especie) |> inner_join(nomes, by = "especie") |>
    inner_join(distinct(nm, nome, tax_id), by = "nome", relationship = "many-to-many") |> distinct(especie, tax_id)
  bi_tax <- nm |> mutate(bi = str_extract(nome, "^[A-Z][a-z-]+ [a-z-]+")) |> distinct(bi, tax_id) |> filter(bi %in% par$bi)
  novos <- par |> filter(fonte == "NCBI") |> inner_join(bi_tax, by = "bi", relationship = "many-to-many") |>
    anti_join(ja, by = c("especie", "tax_id")) |> distinct(especie, bi)
  par <- bind_rows(semi_join(par, novos, by = c("especie", "bi")) |> filter(fonte == "NCBI"), filter(par, fonte == "BOLD"))
  msg(nrow(par), " pares fora dos táxons já buscados")

  # fora: nome do banco e nome buscado estão os dois no WCVP, como espécies aceitas diferentes
  # (fica para julgar se algum dos dois falta ou não tem posição definida)
  w <- ler_wcvp(Sys.getenv("WCVP_ZIP"))
  wn <- w |> filter(taxon_name %in% c(par$bi, par$nome), taxon_status != "Unplaced", !is.na(accepted_plant_name_id)) |>
    left_join(select(w, id = plant_name_id, aceito = taxon_name), by = c("accepted_plant_name_id" = "id")) |>
    filter(!is.na(aceito)) |> mutate(aceito = word(aceito, 1, 2)) |>
    summarise(aceito = paste(sort(unique(aceito)), collapse = ";"), .by = taxon_name)
  par <- par |> left_join(rename(wn, wcvp_banco = aceito), by = c("bi" = "taxon_name")) |>
    left_join(rename(wn, wcvp_buscado = aceito), by = c("nome" = "taxon_name")) |>
    mutate(outra = !is.na(wcvp_banco) & !is.na(wcvp_buscado) &
             map2_lgl(strsplit(wcvp_banco, ";"), strsplit(wcvp_buscado, ";"), \(x, y) !any(x %in% y)))
  msg("de outra espécie no WCVP (fora): ", sum(par$outra), " pares; ficam ", sum(!par$outra))
  par <- filter(par, !outra)
}
msg(nrow(par), " candidatos; consultando o GenBank")
cand <- unique(par$bi[par$fonte == "NCBI"])
n <- setNames(ncbi_conta_lote(paste0(termo_ncbi_vec(cand), if (COM_DNA) paste0(" AND (", FILTRO, ")"))), cand)
out <- par |> mutate(n = ifelse(fonte == "NCBI", n[bi], map_int(bi, \(b) sum(bold$n_bold[bold$nome == b | startsWith(bold$nome, paste0(b, " "))]))),
                     ameacada = str_detect(coalesce(categoria_ameaca, ""), "^(CR|EN|VU)")) |>
  filter(is.na(n) | n > 0) |>
  arrange(desc(ameacada), especie) |>
  select(especie, situacao, categoria_ameaca, ameacada, nome_buscado = nome, nome_banco = bi, fonte, tipo, n, any_of(c("wcvp_banco", "wcvp_buscado")))
gravar_csv(out, if (COM_DNA) "validacao/grafias_com_dna.csv" else "validacao/grafias.csv")
msg("com registro: ", n_distinct(out$especie), " espécies (", n_distinct(out$especie[out$ameacada]), " ameaçadas)")
