# Curva de atenuação Substrato(α/β) × espessura da camada superior (Mini-X Ag + XR-100SDD)

Exemplo padrão: Pb(Lα/Lβ) × espessura de Ni, para Ni sobre Pb.

Metodologia: Pessanha et al., *Spectrochim. Acta B* 156 (2019) 1–6.

## Escolher as duas camadas da amostra

A amostra tem uma **camada superior** (o objeto cuja espessura se quer medir)
sobre um **substrato** (camada inferior). Os dois materiais e a espessura do
substrato são escolhidos no macro, sem recompilar.

### Onde mudar

| Macro | Linha | O que define |
|---|---|---|
| `macros/curva_atenuacao.mac` | 34 | `TOP_MAT` — material da camada superior |
| | 37 | `BOT_MAT` — material do substrato |
| | 42 | `BOT_T_UM` — espessura do substrato, em µm |
| | 53 | `OUTDIR` — pasta de saída (mude junto, senão sobrescreve a varredura anterior) |
| | 105, 109, 114 | espessuras da camada superior varridas, em **nm** |
| `macros/teste_rapido.mac` | 16–18 | substrato, espessura e camada superior, direto nos comandos |
| | 28 | espessuras testadas, em nm |
| `run_batch.mac` | 22–25 | substrato, camada superior e as duas espessuras (run único) |
| | 34 | nome do arquivo de saída |

Em `curva_atenuacao.mac`, as linhas 16–42 já trazem as opções comentadas:
basta descomentar a linha desejada (tirar o `#`) e comentar a ativa. Por
exemplo, para Au sobre branco de chumbo:

```
#/control/alias TOP_MAT   G4_Ni
/control/alias TOP_MAT   G4_Au
#/control/alias BOT_MAT   G4_Pb
/control/alias BOT_MAT   LeadWhite
...
/control/alias OUTDIR    output/Au_sobre_LeadWhite
```

Os comandos por trás dos aliases, que também podem ser usados em qualquer macro
ou no modo interativo:

```
/xrf/sample/topMaterial     G4_Ni      # camada superior
/xrf/sample/topThickness    2.5 um     # 0 = só o substrato (padrão puro)
/xrf/sample/bottomMaterial  G4_Pb      # substrato
/xrf/sample/bottomThickness 1000 um
```

### Materiais disponíveis

- **Qualquer material NIST do Geant4.** Elementos puros como `G4_<símbolo>`
  (`G4_Ni`, `G4_Au`, `G4_Cu`, `G4_Fe`, `G4_Ti`, `G4_Ag`, …) e compostos como
  `G4_CALCIUM_CARBONATE` ou `G4_WATER`. A lista completa sai com
  `/material/nist/listMaterials all` no modo interativo.
- **Definidos no código** (`SDDDetectorConstruction.cc`):
  - `LeadWhite` — branco de chumbo, 2PbCO₃·Pb(OH)₂, 6.14 g/cm³;
  - `CuFe_99.48_0.52` — liga Cu-Fe (99.48 % / 0.52 % em massa), 8.94 g/cm³.

Um nome inválido imprime `Error: Material ... not found!` e mantém o material
anterior, então confira o log. O cabeçalho de cada espectro `.txt` registra
`top_material` e `bottom_material` usados.

### Combinações prontas

| Amostra | `TOP_MAT` | `BOT_MAT` | `BOT_T_UM` |
|---|---|---|---|
| Ni sobre Pb (padrão) | `G4_Ni` | `G4_Pb` | 1000 |
| Au sobre Pb | `G4_Au` | `G4_Pb` | 1000 |
| Ni sobre branco de chumbo | `G4_Ni` | `LeadWhite` | 1000 |
| Ni sobre Cu | `G4_Ni` | `G4_Cu` | 1000 |
| Ni sobre liga Cu-Fe | `G4_Ni` | `CuFe_99.48_0.52` | 500 |

A análise lê os materiais do cabeçalho dos espectros e escolhe sozinha as
linhas do substrato. Elementos com linhas já tabeladas:

| Série | Elementos do substrato |
|---|---|
| L (Lα/Lβ) | Pb, Au, Bi, W |
| K (Kα/Kβ) | Ti, Cr, Fe, Ni, Cu, Zn, Mo, Ag |

`LeadWhite` conta como Pb e `CuFe_99.48_0.52` como Cu. Para outro elemento,
acrescente as energias em `LINHAS` no começo de `scripts/analisar_atenuacao.py`.
A curva teórica (B_teo) só é desenhada para camada de Ni, o único material
com tabela de atenuação em `scripts/xrf_tabelas.py`.

## Como rodar

Rode a partir de uma pasta que contenha `macros/`. A pasta `data/` pode estar ali ou um ou dois níveis acima (`../data`, como em `build/`), ou em `$XRF_DIR/data`.

```bash
# 1. teste rápido (3 espessuras, 1e6 fótons cada)
./XrayFluo macros/teste_rapido.mac 5
python3 scripts/analisar_atenuacao.py output/teste

# 2. varredura completa 0–100 um
./XrayFluo macros/curva_atenuacao.mac 5
python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb

# 3. espessura da folha medida (razão digitada ou espectro .mca)
python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb --razao-exp 1.21 0.02
python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb \
        --mca folha_Ni.mca --mca-padrao padrao_Pb.mca --mca-cal <keV/canal> <offset> --ajustar-fwhm
```

O `5` no comando seleciona a geometria do SDD com amostra de duas camadas no `XrayFluoSimulation.cc`.

## O que mudou

| Parte | Antes | Agora |
|---|---|---|
| Fonte | GPS, feixe "lápis", espectro Kramers de anodo de **Al** 30 kV, tubo a 40° do SDD | `SDDTubeSource` + `G4ParticleGun`: **feixe cônico** (spot 1.3 mm), espectro **Mini-X Ag 30 kV** (tensão máxima da bancada), tubo a **45°** do SDD |
| Amostra | placa Cu-Fe 0.5 mm, centro no ponto focal | **duas camadas**: superior (`TopLayer`, ex. Ni) sobre a placa original (substrato, ex. Pb 1 mm); a **superfície** fica no ponto focal e as posições são recalculadas a cada mudança de espessura, com verificação de sobreposição |
| Detector | — | **inalterado** |
| Saída | `SDD.root` sobrescrito a cada run | um arquivo por espessura: `.root` + `.txt` com o espectro cru (h1.4: depósito por evento, bins de 10 eV, sem alargamento) e a espessura no cabeçalho |

## Comandos novos

```
/xrf/sample/topMaterial     G4_Ni          # camada superior
/xrf/sample/topThickness    2.5 um         # 0 = só o substrato (padrão puro)
/xrf/sample/bottomMaterial  G4_Pb          # ou LeadWhite (2PbCO3.Pb(OH)2, 6.14 g/cm3)
/xrf/sample/bottomThickness 1000 um
/xrf/source/spectrumFile    data/miniX_Ag_30kV.dat
/xrf/source/distance        50 mm          # anodo -> ponto focal
/xrf/source/angleToDetector 45 deg         # ângulo entre os eixos do tubo e do SDD
/xrf/source/spotSize        1.3 mm         # define a abertura do cone
/xrf/source/halfAngle       0.75 deg       # alternativa ao spotSize
/xrf/source/monoEnergy      20 keV         # testes (0 = usa o espectro)
/xrf/source/print
```

`/target/tilt 22.5 deg` deixa a normal da amostra na bissetriz do V, com incidência e saída a 22.5° da normal. Use `/target/tilt 0 deg` para o SDD olhar ao longo da normal.

Os comandos `/target/*` continuam valendo e agem sobre o substrato. `/target/position` agora é o **deslocamento** da amostra em relação ao ponto focal.

## Espectro do tubo

O padrão é `data/miniX_Ag_30kV.dat`: o Mini-X da bancada emite no máximo 30 keV.

O script `scripts/calibrar_espectro_miniX_Ag.py` digitaliza a curva da Amptek (50 kV, `data/amptek_miniX_Ag_50kV_digitalizado.csv`) e ajusta um modelo físico:

- Kramers;
- autoabsorção no alvo de Ag;
- janela de Be de 127 µm;
- uma correção empírica suave.

A 50 kV o modelo reproduz a curva com 2 % de erro, e a razão Kβ/Kα = 0.21 bate com a literatura. Os gráficos estão em `data/calibracao_miniX_Ag.png` e `data/espectro_miniX_Ag_30kV.png`.

**O espectro de 30 kV é extrapolação do modelo.** O contínuo vai até 30 keV, e as linhas Ag K caem com (U−1)^1.67 para 1.9 % dos fótons. Cerca de 47 % dos fótons ficam acima da borda L3 do Pb (13.04 keV).

Para outra tensão, rode `python3 scripts/calibrar_espectro_miniX_Ag.py --kvp 25`. Se você medir o espectro direto do tubo, use esse arquivo no lugar do modelo.

## Análise (Eqs. 1–4)

- **Convolução.** O script convolui o espectro cru com FWHM(E) = √(E0² + 2.35²·F·E·w), com w = 3.7 eV (Eq. 2).
  - Os padrões são E0 = 60 eV e F = 0.115.
  - Com `--ajustar-fwhm`, E0 e F são ajustados nos picos do `.mca`.
- **Eficiência desligada por padrão.** O Geant4 já transporta os fótons pela janela de Be e pelo Si, então aplicá-la de novo contaria duas vezes. `--eficiencia` liga, se quiser comparar.
- **Materiais.** O substrato e a camada vêm do cabeçalho dos espectros (`bottom_material`, `top_material`). A série é L para Pb, Au, Bi e W, e K para os demais. `--elemento-base`, `--serie` e `--elemento-camada` forçam outra escolha. Se uma linha da camada cair dentro da região α ou β do substrato (ex. Ni Kβ perto de Cu Kα), o script avisa.
- **Áreas líquidas.** Linhas α e β do substrato (ex. Pb Lα 10.45–10.55 keV e Pb Lβ 12.31–12.79 keV), com fundo linear em janelas laterais.
- **Ajuste.** R(d) = A·exp(−B·d), com R². O B ajustado é comparado com o teórico (μ1−μ2)ρ/cos 22.5°, que vale 0.067 /µm para Ni sobre Pb.
- **Inversão.** d = ln(A/R_exp)/B, com propagação do erro.
- **Saídas** (na pasta dos espectros):
  - `curva_atenuacao_artigo.png` — **gráfico principal**: razão do substrato (α/β) × espessura da camada superior, no estilo das Figs. 4a/5 do artigo. Eixo linear, banda de 1σ do ajuste, tabela com A, B e R², e a espessura medida quando há `--razao-exp` ou `--mca`. `--xmax-artigo` limita o eixo x.
  - `curva_atenuacao.png` — a mesma curva em escala log, ao lado dos espectros convoluídos.
  - `curva_atenuacao_espectros.png` — todos os espectros sobrepostos.
  - `curva_atenuacao.csv` e `.json` — áreas, razões e parâmetros do ajuste.
- **Idioma dos gráficos.** O texto dos gráficos sai em português; `--lang en` troca para inglês. Comentários e mensagens de terminal dos scripts estão em inglês, como no restante do código.
- **Sinal de B.** B > 0: a razão cai com a espessura (ex.: Ni sobre Pb). B < 0: a razão sobe, porque a linha β é mais absorvida (ex.: Au sobre Pb, Fig. 5 do artigo).

**Limite físico:** com Ni, o sinal de Pb Lα cai como ~exp(−0.2·d[µm]). Acima de ~30–40 µm praticamente nenhum fóton de Pb L sai da amostra, nem na simulação nem no experimento. Esses pontos da varredura 0–100 µm aparecem no gráfico como "fora do ajuste".
