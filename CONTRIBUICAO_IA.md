# Declaração de uso de Inteligência Artificial

Este documento registra, de forma aberta, como ferramentas de inteligência
artificial (IA) generativa foram usadas neste projeto. Ele acompanha o código
para que qualquer pessoa possa saber quais partes tiveram participação de IA,
como essas partes foram verificadas e o que ainda precisa ser validado.

O trabalho será apresentado no Instituto de Física da USP (IFUSP), que adota
práticas de Ciência Aberta. Por isso, código, dados de entrada, macros e
scripts de análise são públicos neste repositório, e esta declaração faz parte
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

**A confirmar pelo autor.** Os pacotes entregues nessas sessões
(`xrf_curva_atenuacao*.zip`) também continham os arquivos abaixo. Marque
quais tiveram participação de IA e apague o que não se aplica:

- [ ] `src/SDDDetectorConstruction.cc`, `include/SDDDetectorConstruction.hh` — amostra de duas camadas, comandos `/xrf/sample/` e `/target/`
- [ ] `src/SDDPrimaryGeneratorAction.cc`, `include/SDDPrimaryGeneratorAction.hh` — troca do GPS pelo `SDDTubeSource`
- [ ] `src/SDDRunAction.cc`, `include/SDDRunAction.hh` — gravação do espectro cru em texto
- [ ] `src/SDDHistoManager.cc`, `src/SDDdigitize.cc` — histograma h1.4 (espectro sem alargamento)
- [ ] `src/SDDActionInitialization.cc`, `include/SDDActionInitialization.hh`
- [ ] `scripts/calibrar_espectro_miniX_Ag.py` — modelo e calibração do espectro do tubo
- [ ] `scripts/xrf_tabelas.py` — tabelas de coeficientes de atenuação
- [ ] `data/amptek_miniX_Ag_50kV_digitalizado.csv`, `data/miniX_Ag_*.dat` — digitalização da curva da Amptek e espectros gerados
- [ ] `README_curva_atenuacao.md` (versão original), `run_batch.mac`, `vis_check.mac`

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

## 3. Verificação feita

O que foi conferido durante a sessão de organização:

- **Compilação:** o projeto compila do zero com Geant4 11.4.2, sem erros nem
  avisos.
- **Execução:** a geometria 5 roda e grava espectros; a troca de materiais
  pelos macros foi testada (Au sobre LeadWhite, Ni sobre Cu, Au sobre Pb).
- **Análise:**
  - Ni sobre Pb, varredura completa do autor: B ajustado = 0.082 ± 0.004 µm⁻¹,
    contra 0.067 µm⁻¹ do cálculo teórico (razão 1.22), R² = 0.984.
  - Au sobre Pb e Ni sobre Cu, testes curtos: B < 0, o comportamento esperado
    quando a linha β é mais absorvida pela camada (Fig. 5 do artigo). Esses
    testes têm pouca estatística e servem só para checar o código.
- **Calibração do tubo:** depois da reescrita do script, as tabelas
  `data/miniX_Ag_*.dat` regeneradas têm valores numéricos idênticos aos
  anteriores.

## 4. Pontos que ainda exigem validação independente

Código gerado por IA pode estar sintaticamente correto e conter erros de física
ou valores numéricos imprecisos. Antes de usar os resultados em publicação:

1. **Constantes físicas.** As energias das linhas de raios X (`LINES` em
   `scripts/analisar_atenuacao.py`) e os coeficientes de atenuação
   (`scripts/xrf_tabelas.py`) devem ser conferidos contra fontes primárias,
   por exemplo o NIST XCOM e as tabelas de energias de raios X do NIST ou do
   X-ray Data Booklet. Valores escritos por um modelo de linguagem não contam
   como fonte.
2. **Diferença entre ajuste e teoria.** No caso Ni sobre Pb, o B simulado é
   22 % maior que o teórico. A causa (geometria do feixe cônico, ângulo de
   saída efetivo, fundo sob as linhas ou outra) ainda não foi investigada.
3. **Espectro do tubo a 30 kV.** É extrapolado de uma curva de 50 kV por um
   modelo físico simplificado. O ideal é medir o espectro do tubo.
4. **Comparação com o experimento.** A curva simulada precisa ser comparada
   com padrões medidos na bancada (por exemplo `--mca-padrao`) antes de ser
   usada para determinar espessuras.
5. **Problemas conhecidos do código:** o programa termina com falha de
   segmentação depois de gravar os resultados, e há sobreposição de 12.5 µm
   entre volumes do detector (`window`/`solder` com `cover`). Nenhum dos dois
   foi corrigido.

## 5. Reprodutibilidade

| Item | Versão usada |
|---|---|
| Geant4 | 11.4.2 (conda) |
| Python | 3.14.7 |
| NumPy / SciPy / Matplotlib | 2.5.2 / 1.18.1 / 3.11.2 |

Os macros, os espectros de entrada e os scripts de análise estão no
repositório. As saídas da simulação (`output/`, `*.root`) não são
versionadas, mas podem ser regeneradas com os comandos do
[README_curva_atenuacao.md](README_curva_atenuacao.md).

Para transparência adicional, os registros das conversas com a IA podem ser
arquivados junto ao trabalho (por exemplo em `docs/ia/`) ou disponibilizados
mediante pedido.

## 6. Como citar o uso de IA

Sugestão de texto para a seção de métodos ou de agradecimentos de trabalhos
derivados deste código:

> Partes do código de simulação e de análise (fonte do tubo de raios X,
> macros de varredura e script de análise da curva de atenuação) foram
> escritas com o auxílio do assistente de IA Claude (Anthropic). Todo o código
> foi revisado, testado e validado pelo autor, que é responsável pelo
> conteúdo. Detalhes em `CONTRIBUICAO_IA.md` no repositório do projeto.

## 7. Créditos de terceiros

O uso de IA não substitui os créditos aos códigos de base. Veja a seção
[Créditos do README](README.md#créditos): o exemplo `xray_fluorescence` do
Geant4 (E. Guardincerri, A. Mantero e Colaboração Geant4) e o
SDD-Spectrometer-Simulation (K. Kumar et al., Int. J. Mol. Sci. 2024).
