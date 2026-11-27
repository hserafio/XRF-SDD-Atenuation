# XRF com SDD em Geant4 — curva de atenuação (Mini-X Ag + XR-100SDD)

Simulação Monte Carlo em Geant4 de um arranjo de fluorescência de raios X
(XRF) de bancada: tubo Amptek Mini-X (anodo de Ag), amostra em duas camadas
(ex. Ni sobre Pb) e detector Amptek XR-100 SDD. O objetivo é construir a curva
de atenuação da razão Lα/Lβ (ou Kα/Kβ) do substrato em função da espessura
da camada superior, seguindo a metodologia de Pessanha et al. (2019).

O projeto **não foi escrito do zero**: ele combina dois códigos de terceiros,
listados em [Créditos](#créditos), com as adições descritas abaixo.

## Estrutura

| Caminho | Conteúdo | Origem |
|---|---|---|
| `XrayFluo.cc`, `src/XrayFluo*`, `include/XrayFluo*` | aplicação XrayFluo (geometrias 1–4, física, análise) | exemplo avançado `xray_fluorescence` do Geant4 |
| `src/SDD*`, `include/SDD*` | geometria e resposta do detector XR-100 SDD | SDD-Spectrometer-Simulation (K. Kumar) |
| `src/SDDTubeSource.cc`, `include/SDDTubeSource.hh` | fonte cônica do tubo Mini-X com espectro tabelado | novo neste projeto |
| `data/` | espectros do Mini-X Ag (30/40/50 kV) e curva digitalizada da Amptek | novo neste projeto |
| `macros/` | varredura de espessuras, teste rápido, ponto único | novo neste projeto |
| `scripts/` | calibração do espectro do tubo e análise da curva de atenuação | novo neste projeto |
| `*.dat`, `livermore.mac`, `vis.mac`, `initInter.mac` | dados e macros originais do exemplo | exemplo `xray_fluorescence` |
| `README.XrayFluo`, `History` | README e histórico originais do exemplo | exemplo `xray_fluorescence` |

## Compilação

Requer Geant4 11.x (testado com 11.4) com dados de baixa energia (G4EMLOW) e,
para os scripts, Python 3 com `numpy`, `scipy`, `matplotlib` e `Pillow`
(este último só para a calibração do espectro).

```bash
mkdir build && cd build
cmake ..
make -j$(nproc)
```

O CMake copia `macros/` e `scripts/` para `build/`. A pasta `data/` é
procurada em `./`, `../`, `../../` ou em `$XRF_DIR`.

## Execução

O segundo argumento escolhe a geometria; `5` é o arranjo do SDD com a amostra de duas camadas.

```bash
./XrayFluo macros/teste_rapido.mac 5
python3 scripts/analisar_atenuacao.py output/teste
```

Os materiais das duas camadas da amostra se escolhem no macro, sem
recompilar: em `macros/curva_atenuacao.mac`, linhas 34 (`TOP_MAT`), 37
(`BOT_MAT`) e 42 (`BOT_T_UM`). As opções prontas e a lista de materiais estão
em [Escolher as duas camadas da amostra](README_curva_atenuacao.md#escolher-as-duas-camadas-da-amostra).

Comandos, macros, calibração do espectro e detalhes da análise estão em
[README_curva_atenuacao.md](README_curva_atenuacao.md). As geometrias 1–4
do exemplo original continuam disponíveis; veja [README.XrayFluo](README.XrayFluo).

## Créditos

### Exemplo `xray_fluorescence` do Geant4

A base da aplicação (XrayFluo) é o exemplo avançado
`examples/advanced/xray_fluorescence`, distribuído com o Geant4.

- Autores originais: **Elena Guardincerri** e **Alfonso Mantero** (INFN Genova).
- Manutenção e contribuições (ver [History](History)): S. Guatelli,
  L. Pandola, G.A.P. Cirrone, J. Allison, J. Perl, G. Cosmo, G. Folger,
  P. Mato, G. Barrand, I. Hrivnacova, B. Morgan, entre outros membros da
  Colaboração Geant4.

### Modelo do detector SDD

As classes `SDD*` (exceto `SDDTubeSource`) vêm do projeto
**SDD-Spectrometer-Simulation**, um modelo do detector Amptek XR-100 FastSDD
com ruído de Fano e eletrônico.

- Autor: **Kunal Kumar** (Otto-von-Guericke-Universität Magdeburg).
- Se usar este código, cite:

  > Kumar K, Fachet M, Hoeschen C. *High-Spatial-Resolution Benchtop X-ray
  > Fluorescence Imaging through Bragg-Diffraction-Based Focusing with Bent
  > Mosaic Graphite Crystals: A Simulation Study.* Int J Mol Sci. 2024;
  > 25(9):4733. doi: [10.3390/ijms25094733](https://doi.org/10.3390/ijms25094733).
  > PMID: 38731956; PMCID: PMC11083219.

Algumas dessas classes foram adaptadas para este arranjo (amostra em duas
camadas, fonte do tubo, saída por espessura). Os arquivos modificados
indicam isso no cabeçalho.

### Metodologia e dados

- Curva de atenuação e equações de análise (Eqs. 1–4): S. Pessanha et al.,
  *Spectrochimica Acta Part B* 156 (2019) 1–6.
- Espectro do tubo: digitalizado da curva publicada pela Amptek para o
  Mini-X (Ag, 50 kV) e ajustado por modelo físico em
  `scripts/calibrar_espectro_miniX_Ag.py`. Parâmetros do detector: manuais
  da Amptek para o XR-100 SDD.

## Licença

O código derivado do Geant4 segue a
[Geant4 Software License](http://cern.ch/geant4/license), conforme o
cabeçalho de cada arquivo. O código do SDD foi distribuído pelo autor como
livre para usar, compartilhar e modificar, com a citação acima. As adições
deste projeto seguem os mesmos termos da Geant4 Software License.

## Uso de inteligência artificial

Partes deste projeto foram escritas com o auxílio do assistente de IA Claude
(Anthropic) e revisadas e validadas pelo autor. O que foi feito com IA, como
foi verificado e o que ainda precisa de validação independente estão em
[CONTRIBUICAO_IA.md](CONTRIBUICAO_IA.md).
