# Artigo conjunto: cobertura por marcador e por origem (plantas)

Plano geral e parte dos animais: `/home/ricardo/dev/tetrapoDNA/notas/artigo-marcadores.md`.
Aqui só as plantas. Feito em 2026-12-02 na lista de 2026-11-29 (35.207 espécies); complemento em
2026-12-03 com as 13 que ganharam DNA no BOLD, as 51 das grafias, as grafias das "com DNA" e a
conferência das sem marcador: 18.359 "com DNA".

## Como rodar

Nesta ordem (1 dentro de `systemd-inhibit`; retoma pelo cache em `data/cache/marcadores/`, fora do git):

1. `scripts/marcadores.R` (GenBank; ~1h30, quase tudo busca de IDs). Funções em `R/marcadores.R`.
   Espécie que ganhou DNA depois: `scripts/marcadores.R complemento` (minutos); com um CSV de
   `especie`, refaz também essas.
2. `scripts/marcadores_bold.R` (BOLD, Data Package de 2026-11-27; segundos).
3. `scripts/camadas.R` (tabela das camadas e lista das ameaçadas).
4. `scripts/confere_sem_marcador.R` (o que têm as "com DNA" sem marcador; ~10 min).

Saídas: `data/marcadores.csv` (por espécie), `data/marcadores_registros.csv.gz` (GenBank),
`data/marcadores_bold_registros.csv.gz` (BOLD), `validacao/marcadores/camadas.csv` e `ameacadas.csv`.
O cache de IDs é da lista congelada em `_alvo.rds`: para refazer tudo, apagar a pasta do cache.

## O que conta como marcador

- **rbcL, matK:** gene no título. "matK-like"/"rbcL-like" (UNVERIFIED) não contam, como nos animais:
  76 espécies sem nenhum dos 4 marcadores só têm esses.
- **ITS2:** o título diz ITS2 (sozinho ou no conjunto ITS1-5.8S-ITS2). `n_ITS` é o conjunto; o ITS
  genérico do título não conta como ITS2. No BOLD, o "ITS" conta como ITS2 a partir de 450 bases
  (regra minha, não validada).
- **trnL:** o íntron trnL(UAA), que é o do eDNA, conferido na sequência (`tem_intron()`: primers g/h
  ou éxon 3' longe do começo). Só o espaçador trnL-trnF fica em `n_trnLF`; pelo título sozinho,
  `n_trnL_titulo`. Nos registros do BOLD vale o código do marcador (trnL, cp-trnL-intron).
- **Plastoma completo:** vale para rbcL, matK e trnL; de 10 a 100 kb vale a anotação, porque
  holoparasitas e mico-heterotróficas (Balanophoraceae, *Prosopanche*, *Pogoniopsis*, *Cuscuta*)
  perderam esses genes. Plastoma parcial e íntron do trnK: anotação.

## Teste da consulta (`scripts/teste_consulta_marcadores.R`)

Duas amostras de espécies "com DNA" (56 e 53 espécies; 8.831 e 5.043 registros), contra a anotação
completa (rbcL, matK, ITS2) e contra a sequência (trnL). As expressões foram ajustadas na 1ª; na 2ª
(`SEMENTE=20261203`, `validacao/marcadores/amostra2/`) ainda mudaram o filtro do trnK (6 registros de
matK perdidos) e o teste do trnL (samambaias): nesses dois pontos ela não é independente.

- Registros achados (2ª amostra): rbcL 330/330, matK 233/233 (227 antes do trnK), ITS2 611/611,
  ITS 573/573.
- Nenhuma espécie perde marcador nas duas amostras. trnL só pelo título daria 3 espécies a mais
  (40 × 38 e 33 × 32): por isso a passada confere a sequência.
- País do esummary × registro completo: 600/600 iguais. Na passada, 51,7% dos registros com marcador
  têm país (50.684 de 98.108): "do Brasil" é **piso**.
- **O FILTRO perdia títulos que não dizem o gene**, o que as duas amostras não pegaram: plastoma
  depositado como "chloroplast sequence" ou "plastid, partial sequence" e o conjunto
  "ETS-18S-ITS1-5.8S-ITS2-26S". Corrigido em 2026-12-03 (valem a anotação e o título); 6 espécies
  ganharam marcador. As que mudam foram achadas por busca geral em Tracheophyta e refeitas, não pela
  passada inteira.

## Resultado

GenBank: 98.108 pares espécie × registro com marcador. BOLD: 38.585
sequências de 10.079 espécies, 9.444 só no BOLD; 19 acessos do GenBank ganharam o Brasil pelo BOLD.
668 sinônimos de mais de uma espécie ficaram fora do BOLD.

Camadas (%):

| | Espécies | 1. qualquer DNA | 2. algum dos 4 | 3. dos 4, do Brasil | rbcL | matK | ITS2 | trnL |
|---|---|---|---|---|---|---|---|---|
| Todas | 35.207 | 52,1 | 47,6 | 19,3 | 20,9 | 24,2 | 34,7 | 24,4 |
| angiospermas | 33.796 | 51,5 | 47,0 | 19,0 | 19,3 | 24,7 | 35,9 | 24,3 |
| samambaias e licófitas | 1.386 | 68,0 | 63,4 | 26,5 | 59,7 | 11,5 | 5,2 | 27,9 |
| gimnospermas | 25 | 72,0 | 68,0 | 16,0 | 68,0 | 56,0 | 52,0 | 36,0 |
| Não ameaçadas | 31.507 | 52,8 | 48,4 | 19,4 | 21,9 | 24,9 | 35,2 | 25,0 |
| **Ameaçadas (Portaria MMA 1.783/2026), espécie listada** | **3.682** | **46,1** | **40,9** | **18,7** | 12,0 | 18,3 | 30,3 | 19,5 |
| CR (com as 2 possivelmente extintas) | 722 | 38,5 | 33,0 | 15,4 | 8,0 | 14,1 | 24,1 | 13,6 |
| EN | 2.129 | 47,0 | 41,8 | 18,5 | 11,5 | 18,4 | 31,1 | 20,2 |
| VU | 831 | 50,3 | 45,4 | 22,0 | 16,6 | 21,8 | 33,8 | 23,1 |
| Só infraespecífico | 18 | 66,7 | 61,1 | 27,8 | 33,3 | 22,2 | 50,0 | 33,3 |
| Endêmicas | 20.246 | 43,0 | 38,2 | 20,1 | 11,2 | 17,0 | 28,6 | 17,9 |
| Não endêmicas | 14.548 | 65,4 | 61,2 | 18,4 | 34,6 | 34,5 | 43,6 | 33,8 |

Leituras:
- A camada 2 tira ~5 pontos da 1 (nos tetrápodes, ~3). A camada 3 é a grande
  perda: só 18,7% das ameaçadas têm algum dos 4 marcadores de amostra coletada no Brasil.
- Nenhum marcador cobre bem as plantas: o ITS2, o mais coberto, chega a 34,7%; nas samambaias ele
  falta (5,2%) e o rbcL domina (59,7%). Contraste bom para o artigo: não há um marcador só.
- A ameaça pesa na camada 1 (46,1 × 52,8%) e na 2; na 3 a diferença quase some (18,7 × 19,4%).
- As 5 "a verificar" quase não mudam (melhor caso +0,1 ponto na camada 1).

## A conferir

- [x] Espécies "com DNA" sem nenhum dos 4 marcadores: eram 1.604, hoje **1.590** (191 ameaçadas
      listadas). Os 8.032 registros das 1.603 no GenBank lidos sem filtro, com a anotação
      (`scripts/confere_sem_marcador.R`, `validacao/marcadores/sem_marcador.csv`): 1.414 só têm
      outros locos (1.078 delas algum plastidial, 202 ETS), 94 só o espaçador trnL-trnF, 77 só
      "matK-like" (regra: não conta), 1 só ITS genérico, 4 só BOLD. Em 63 a anotação dá trnL, mas é o
      rpl32-trnL(UAG). Sem ITS2 escondido nos 112 registros com ITS (106 espécies; motivo do 5.8S na
      sequência, que acha 195/200 ITS2 conhecidos).
- [x] **346 "UNVERIFIED: ... chloroplast sequence" ficam de fora** (decisão de 2026-12-03), como os
      "-like", e **o artigo cita isso nos métodos**: 252 espécies, muitas orquídeas, 57 a 186 kb,
      quase todas sem anotação (as anotadas contam). Se todas contassem: rbcL +80, matK +110, trnL
      +118; 42 espécies ganhariam algum marcador e 49 algum do Brasil (7 ameaçadas em cada; sem
      refazer as camadas).
- [x] **7 "com DNA" só pelo BOLD** cuja sequência o GenBank hoje dá a outra espécie da lista viraram
      **"a verificar"** (decisão de 2026-12-03; `data-raw/bold_outra_especie.csv`, regra em
      `R/junta.R`): *Habenaria bahiensis*, *H. humilis*, *H. nabucoi*, *Maxillaria ochroleuca*,
      *Strychnos nigricans*, *S. poeppigii*, *S. schultesiana*. Nenhuma ameaçada. Só foram procuradas
      entre as sem marcador, com acesso sob outra espécie da lista.
- [x] 13 espécies "sem DNA" tinham rbcL ou matK no Data Package do BOLD (uma ameaçada: *Simira
      grazielae*, CR). Painel corrigido em 2026-12-03 (e *Bauhinia acuruana* virou "sem DNA": o
      registro dela no BOLD não tem sequência). Outras 27 com sequência no BOLD estão "a verificar". Lista:
      `validacao/marcadores/bold_fora_do_painel.csv`.
- [x] Ameaçadas sem DNA: na espécie listada são **1.990 sem DNA e 5 "a verificar"** (mais 6 só por
      infraespecífico). Amostra de 100 "sem DNA" mais as 5 "a verificar", checada por caminhos
      independentes e julgada em 2026-12-03 (`validacao/ameacadas/`, semente 20261203):
      **99/100 sem DNA mesmo** (12 delas só com SRA) e **1 falsa órfã** (1%; IC 95% 0,2–5,4%),
      *Pitcairnia burlemarxii* = *P. burle-marxii* no NCBI. Das 5 "a verificar", 2 são sem DNA e 3
      seguem (*Hippeastrum reginae*, *Anathallis gehrtii*, *Lagenocarpus adamantinus*). Julgamento
      assistido por IA, sem auditoria humana.
- [x] **Grafia:** a falsa órfã levou a procurar outras grafias em todo o painel (`scripts/grafias.R`,
      `validacao/grafias.csv`): 74 espécies com candidato, 11 ameaçadas, todas julgadas em 2026-12-03
      (`validacao/grafias_julgamento.csv`). **51 são a mesma espécie (9 ameaçadas)**, 20 são outra
      espécie e 3 seguem em dúvida (*Aristolochia claussenii*, *Clerodendrum rusbyi*, *Hippeastrum
      reginae*). As 51 entraram nos nomes buscados (`data-raw/grafias.csv`, lido por `soma_wcvp()`) e
      nas camadas. Na amostra, fora a grafia, 0/99 falsas órfãs. Hoje: 1.981 ameaçadas sem DNA.
- [x] **Grafia nas "com DNA"** (`scripts/grafias.R com_dna`, 2026-12-03): 134 espécies com candidato
      com registro de marcador; 151 pares saíram antes, por serem de outra espécie no WCVP. Julgadas
      (`validacao/grafias_com_dna_julgamento.csv`): **132 mesma espécie** e 2 outra (*Myrceugenia
      myrcoides* é *M. myrcioides*; *Mimosa lactifolia*, do México). Quase nada mudou: 1 espécie
      ganhou marcador (*Begonia santoslimae*, EN) e 3 ganharam origem brasileira; o Entrez já
      resolvia a maioria. Julgamento assistido por IA.
- [ ] Três vasculares da Portaria sem par na lista (ver `notas/pendencias.md`): *Oocephalus piranii*,
      *Ouratea grandifolia*, *Specklinia gomesferreirae*.
- [ ] `primeiro_marcador` é a data do primeiro depósito de um dos 4 marcadores, não do primeiro DNA.
- [ ] Auditoria humana das expressões, das amostras e das grafias: com Teresa, quando houver a 1ª
      versão do manuscrito (decisão de 2026-12-03).
