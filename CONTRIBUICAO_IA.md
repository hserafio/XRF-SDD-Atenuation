# Declaração de uso de Inteligência Artificial

Este documento registra, de forma aberta, como ferramentas de inteligência
artificial (IA) generativa foram usadas neste projeto. Ele acompanha o código
para que qualquer pessoa possa saber quais partes tiveram participação de IA,
como essas partes foram verificadas e o que ainda precisa ser validado.

Código, dados de entrada, macros e scripts de análise são públicos neste repositório, e esta declaração faz parte
deles.

## 1. Resumo

- **Ferramenta:** Claude, modelo de linguagem da Anthropic. Usado pelo chat
  (claude.ai) e pelo Claude Code (aplicativo desktop).
- **Papel da IA:** assistente de programação e de documentação. A IA escreveu
  rascunhos de código, macros, scripts e textos a partir de pedidos do autor.
- **Papel do autor:** definiu o problema físico, a geometria da bancada, a
  metodologia (Pessanha et al. 2019), os parâmetros experimentais e os
  critérios de aceitação. Revisou, executou e validou o que foi produzido, e
  responde pelo conteúdo científico do trabalho.
- **A IA não é autora.** Ela não assume responsabilidade por resultados e não
  deve ser listada como autora nem citada como fonte de fatos científicos.

## 2. Contribuições da IA por parte do projeto

### 2.1 Sessões anteriores (chat com o Claude)

Informado pelo autor:

| Parte | Arquivo(s) | O que a IA fez |
|---|---|---|
| Macro da curva de atenuação | `macros/curva_atenuacao.mac`, `macros/ponto_espessura.mac`, `macros/teste_rapido.mac` | Estrutura da varredura de espessuras com `/control/foreach`, saída de um espectro por espessura |
| Análise da atenuação | `scripts/analisar_atenuacao.py` | Convolução com a resposta do detector (Eq. 2), áreas líquidas, ajuste exponencial (Eq. 1), inversão para espessura medida, gráficos |
| Fonte do tubo | `src/SDDTubeSource.cc`, `include/SDDTubeSource.hh` | Classe da fonte Mini-X: feixe cônico, leitura e amostragem do espectro tabelado, comandos `/xrf/source/` |

Modelo(s) e datas dessas sessões: _[preencher]_.

### 2.2 Sessão de organização do repositório (Claude Code, 26/11/2026)

Modelo: Claude Opus 5.5 (`claude-opus-5-5`), no Claude Code.

| Parte | O que a IA fez |
|---|---|
| Organização | Moveu `data/`, `macros/` e `scripts/`, que só existiam dentro de `build/`, para a raiz; removeu uma cópia duplicada de cabeçalho e um log de execução; criou o `.gitignore`; fez o `CMakeLists.txt` copiar macros e scripts para o build |
| Créditos | Escreveu o `README.md` com os créditos ao exemplo `xray_fluorescence` do Geant4 e ao SDD-Spectrometer-Simulation (K. Kumar); acrescentou notas de modificação nos cabeçalhos dos arquivos adaptados |
| Instruções de uso | Seção sobre como escolher as duas camadas da amostra; opções prontas comentadas nos macros |
| Análise multi-elemento | Juntou duas versões de `analisar_atenuacao.py`: detecção automática do substrato e da camada pelo cabeçalho dos espectros, linhas K e L de vários elementos, aviso de interferência entre linhas, gráfico Substrato(α/β) × espessura da camada superior, opção `--lang` |
| Estilo de código | Tradução de comentários e mensagens para inglês e só ASCII (convenção do Geant4); cabeçalho Doxygen no `SDDTubeSource`; remoção de um trecho de código inalcançável em `XrayFluoActionInitializer.cc` (restaurado ao original do Geant4) |
| Esta declaração | Rascunho deste documento, a pedido do autor |

O histórico do git registra cada mudança. Commits com participação de IA
levam a linha `Co-Authored-By` correspondente.

## 3. Reprodutibilidade

| Item | Versão usada |
|---|---|
| Geant4 | 11.4.2 (conda) |
| Python | 3.14.7 |
| NumPy / SciPy / Matplotlib | 2.5.2 / 1.18.1 / 3.11.2 |

Os macros, os espectros de entrada e os scripts de análise estão no
repositório. As saídas da simulação (`output/`, `*.root`) não são
versionadas, mas podem ser regeneradas com os comandos do
[README_curva_atenuacao.md](README_curva_atenuacao.md).

## 4. Créditos de terceiros

O uso de IA não substitui os créditos aos códigos de base. Veja a seção
[Créditos do README](README.md#créditos): o exemplo `xray_fluorescence` do
Geant4 (E. Guardincerri, A. Mantero e Colaboração Geant4) e o
SDD-Spectrometer-Simulation (K. Kumar et al., Int. J. Mol. Sci. 2024).
