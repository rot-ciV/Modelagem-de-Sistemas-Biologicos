# Modelagem de Sistemas Biológicos com Grafos e EDOs

Projeto desenvolvido para a disciplina **Projeto e Análise de Algoritmos (PAA)**, com o objetivo de representar modelos biológicos por meio de grafos direcionados com sinais, gerar automaticamente os respectivos sistemas de Equações Diferenciais Ordinárias (EDOs) e analisar seu comportamento ao longo do tempo.

O programa recebe modelos descritos em arquivos JSON e oferece recursos para geração simbólica das equações, exportação de código Python, simulação numérica, análise de nocaute, identificação de ciclos de realimentação e cálculo de uma métrica de influência dos vértices.

---

## Sumário

- [Objetivos e funcionalidades](#objetivos-e-funcionalidades)
- [Modelos incluídos](#modelos-incluídos)
- [Estrutura do repositório](#estrutura-do-repositório)
- [Requisitos](#requisitos)
- [Instalação](#instalação)
- [Como executar](#como-executar)
- [Comandos disponíveis](#comandos-disponíveis)
- [Formato dos arquivos JSON](#formato-dos-arquivos-json)
- [Regras de tradução das arestas em EDOs](#regras-de-tradução-das-arestas-em-edos)
- [Análise de nocaute](#análise-de-nocaute)
- [Análise de ciclos e centralidade](#análise-de-ciclos-e-centralidade)
- [Arquivos gerados](#arquivos-gerados)

---

## Objetivos e funcionalidades

O projeto implementa as seguintes funcionalidades:

1. **Leitura e validação de grafos:** carrega modelos biológicos descritos em JSON, com vértices, arestas, taxas e moduladores.
2. **Geração automática de EDOs:** converte os tipos de interação do grafo em termos matemáticos e monta uma equação para cada variável do sistema.
3. **Geração de código Python:** exporta as equações para um arquivo Python independente, contendo as funções `system` e `ode_system`.
4. **Simulação numérica:** resolve o sistema de EDOs ao longo de um intervalo de tempo e salva os resultados em CSV e em gráfico.
5. **Análise de nocaute:** remove uma variável do modelo, simula o sistema reduzido e compara o resultado com a simulação de referência.
6. **Identificação de ciclos:** procura ciclos positivos e negativos na rede, considerando também os moduladores opcionais.
7. **Análise estrutural:** apresenta informações sobre fontes, dependência da própria variável e ciclos positivos associados aos vértices.
8. **Centralidade – Influência de Sinal:** calcula uma medida de influência e apresenta também a polaridade e a receptividade de cada vértice.
9. **Execução em lote:** permite executar o pipeline completo para todos os arquivos JSON de uma pasta.

## Modelos incluídos

A pasta `models/` contém os quatro exemplos utilizados no trabalho:

| Arquivo | Modelo | Descrição resumida |
|---|---|---|
| `ex1_transicao.json` | Transição e morte | Células precursoras A diferenciam-se em células maduras B, que sofrem morte natural. |
| `ex2_feedback.json` | Feedback positivo com controle inibitório | A estimula seu próprio crescimento e a produção de B; B inibe A e sofre morte natural. |
| `ex3_nicho.json` | Nicho de célula-tronco | S auto-renova e diferencia-se em P, processo estimulado por R; P inibe R. |
| `ex4_imune.json` | Resposta imune a infecção viral | Representa vírus, células infectadas, citocinas e células T citotóxicas. |

Os arquivos de entrada incluem as condições iniciais e os valores dos parâmetros utilizados nas simulações do trabalho. No segundo modelo, a interação `A → B` utiliza a taxa `k1`. No quarto modelo, o autoestímulo de T utiliza `r_T` e é modulado positivamente por C.

## Estrutura do repositório

```text
Modelagem-de-Sistemas-Biologicos/
├── bio_edos.py                 # Programa principal
├── README.md                   # Documentação do projeto
├── relatorio.md                # Documento auxiliar em Markdown
├── models/                     # Modelos de entrada em JSON
│   ├── ex1_transicao.json
│   ├── ex2_feedback.json
│   ├── ex3_nicho.json
│   └── ex4_imune.json
└── out/                        # Resultados gerados pelas execuções
    ├── ex1_transicao/
    ├── ex2_feedback/
    ├── ex3_nicho/
    └── ex4_imune/
```

A pasta `out/` pode ser criada automaticamente durante a execução. Os resultados de uma nova execução são gravados nos caminhos indicados pelo parâmetro `--out`.

## Requisitos

- **Python 3.10 ou superior**.
- Bibliotecas Python:
  - `numpy`
  - `scipy`
  - `sympy`
  - `matplotlib`

Não é necessário instalar ferramentas externas para executar o programa além do Python e das bibliotecas listadas.

## Instalação

Abra um terminal na pasta raiz do repositório, onde está localizado o arquivo `bio_edos.py`.

### Windows (PowerShell ou Prompt de Comando)

Crie e ative um ambiente virtual:

```powershell
py -m venv .venv
.venv\Scripts\activate
```

Instale as dependências:

```powershell
python -m pip install --upgrade pip
python -m pip install numpy scipy sympy matplotlib
```

### Linux ou macOS

Crie e ative um ambiente virtual:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Instale as dependências:

```bash
python -m pip install --upgrade pip
python -m pip install numpy scipy sympy matplotlib
```

O ambiente virtual mantém as dependências do projeto isoladas das demais instalações Python do computador.

## Como executar

Os comandos abaixo devem ser executados na pasta raiz do projeto, com o ambiente virtual ativado.

### Executar todos os modelos

Para processar todos os arquivos `.json` encontrados diretamente na pasta `models/`, executar o pipeline completo e salvar os resultados em `out/`:

```bash
python bio_edos.py all-dir models --out out --tf 120
```

O parâmetro `--tf 120` define o tempo final da simulação. O passo de saída permanece no valor padrão de `0.02`.

### Executar um único modelo

Por exemplo, para executar o pipeline completo do segundo modelo:

```bash
python bio_edos.py all models/ex2_feedback.json --out out/ex2_feedback --tf 120
```

No Windows, os caminhos também podem ser informados com barras normais (`/`), como nos exemplos acima.

## Comandos disponíveis

O programa possui os seguintes subcomandos. Para consultar as opções de qualquer um deles, use `-h` ou `--help`.

| Comando | Finalidade |
|---|---|
| `eq` | Gera e imprime as EDOs simbolicamente, incluindo uma representação em LaTeX. |
| `code` | Gera um arquivo Python com as equações do modelo. |
| `sim` | Executa a simulação e salva o gráfico e os dados em CSV. |
| `knock` | Executa a análise de nocaute para cada variável do modelo. |
| `cycles` | Lista ciclos de realimentação e apresenta a análise estrutural das variáveis. |
| `cent` | Calcula a métrica de centralidade Influência de Sinal. |
| `all` | Executa o pipeline completo para um arquivo JSON. |
| `all-dir` | Executa o pipeline completo para todos os arquivos JSON de uma pasta. |

### Exemplos de uso

**1. Visualizar as equações de um modelo:**

```bash
python bio_edos.py eq models/ex1_transicao.json
```

**2. Gerar o código Python das equações:**

```bash
python bio_edos.py code models/ex1_transicao.json --out out/ex1_transicao
```

O arquivo será salvo, por padrão, em `out/ex1_transicao/modelo_gerado.py`. Também é possível definir outro caminho com `-o` ou `--output`:

```bash
python bio_edos.py code models/ex1_transicao.json -o gerados/modelo.py
```

**3. Executar somente a simulação:**

```bash
python bio_edos.py sim models/ex1_transicao.json --out out/ex1_transicao --tf 120 --dt 0.02
```

**4. Executar a análise de nocaute:**

```bash
python bio_edos.py knock models/ex2_feedback.json --out out/ex2_feedback --tf 120
```

**5. Identificar ciclos e realizar a análise estrutural:**

```bash
python bio_edos.py cycles models/ex3_nicho.json
```

**6. Calcular a centralidade:**

```bash
python bio_edos.py cent models/ex4_imune.json
```

**7. Executar todas as etapas de um modelo:**

```bash
python bio_edos.py all models/ex4_imune.json --out out/ex4_imune --tf 120
```

### Parâmetros comuns

Os comandos que recebem um arquivo JSON aceitam os seguintes parâmetros:

| Parâmetro | Descrição | Padrão |
|---|---|---|
| `json` | Caminho do arquivo JSON do modelo. | Obrigatório |
| `--tf` | Tempo final da simulação. | `100.0` |
| `--dt` | Intervalo entre os pontos de saída da simulação. | `0.02` |
| `--out` | Diretório no qual os arquivos gerados serão salvos. | `out` |

O comando `code` também aceita `-o` ou `--output` para definir diretamente o caminho do arquivo Python gerado. O comando `all-dir` recebe o caminho de uma pasta em vez de um arquivo JSON e aceita `--out`, `--tf` e `--dt`.

Para consultar a ajuda geral:

```bash
python bio_edos.py --help
```

Para consultar a ajuda de um comando específico:

```bash
python bio_edos.py all --help
```

## Formato dos arquivos JSON

Cada modelo utiliza três elementos principais: `variables`, `parameters` e `edges`.

- **`variables`:** lista de variáveis/populações do sistema. Cada variável possui um identificador (`id`), podendo também conter uma descrição (`label`) e um valor inicial (`initial`). Se `initial` não for informado, o programa utiliza `1.0`.
- **`parameters`:** dicionário com os valores numéricos das constantes e taxas utilizadas nas arestas.
- **`edges`:** lista de interações direcionadas. Cada aresta informa a variável de origem (`from`), a variável de destino (`to`), o tipo de interação (`type`) e a taxa (`rate`). Os campos `pos` e `neg` são opcionais.

### Exemplo de entrada

```json
{
  "name": "Exemplo simples",
  "description": "Diferenciacao de A em B, seguida de morte de B.",
  "variables": [
    {"id": "A", "label": "Precursoras", "initial": 10.0},
    {"id": "B", "label": "Maduras", "initial": 1.0}
  ],
  "parameters": {
    "k1": 0.5,
    "d_B": 0.3
  },
  "edges": [
    {"from": "A", "to": "B", "type": "diff", "rate": "k1"},
    {"from": "B", "to": "B", "type": "auto_minus", "rate": "d_B"}
  ]
}
```

O campo `rate` pode receber o nome de um parâmetro definido em `parameters` ou um valor numérico diretamente. Quando uma taxa é informada como texto, mas não existe no dicionário `parameters`, o programa emite um aviso e utiliza `0.1` como valor padrão.

### Tipos de aresta aceitos

| Tipo | Significado | Efeito na equação |
|---|---|---|
| `plus` | Interação positiva direta (`A +→ B`). | Adiciona `rate × A` à equação de B. |
| `minus` | Interação negativa direta (`A −→ B`). | Subtrai `rate × A × B` da equação de B. |
| `diff` | Diferenciação (`A −+→ B`). | Subtrai `rate × A` da equação de A e adiciona o mesmo termo à equação de B. |
| `auto_plus` | Autoestímulo/autorrenovação (`A +→ A`). | Adiciona `rate × A` à equação de A. |
| `auto_minus` | Morte/decaimento próprio (`A −→ A`). | Subtrai `rate × A` da equação de A. |

O programa também reconhece alguns sinônimos, como `+`, `positive`, `-`, `negative`, `-+`, `diferenciacao`, `auto+`, `auto-` e `death`. Uma aresta `plus` ou `minus` cujo vértice de origem e destino sejam iguais é normalizada como `auto_plus` ou `auto_minus`, respectivamente.

### Moduladores opcionais

Uma aresta pode conter os campos `pos` e `neg`:

- **Modulador positivo (`pos`):** cada variável listada multiplica o termo da interação por sua concentração. Exemplo: `"pos": ["R"]` acrescenta o fator `R`.
- **Modulador negativo (`neg`):** cada variável listada acrescenta um fator de inibição na forma `1 / (1 + K_X × X)`. O parâmetro `K_X` pode ser definido em `parameters`; caso não seja informado, o programa utiliza `K_X = 1.0`.

Exemplo de aresta com modulador positivo:

```json
{"from": "S", "to": "P", "type": "diff", "rate": "k_diff", "pos": ["R"]}
```

Nesse caso, o termo de diferenciação é proporcional a `k_diff × S × R`.

## Regras de tradução das arestas em EDOs

O programa cria inicialmente uma equação para cada variável e acumula os termos produzidos pelas arestas:

- **Positiva direta:** `A +→ B` contribui com `+ rate × A × f(Pos, Neg)` em `dB/dt`.
- **Negativa direta:** `A −→ B` contribui com `− rate × A × B × f(Pos, Neg)` em `dB/dt`.
- **Diferenciação:** `A −+→ B` contribui com `− rate × A × f(Pos, Neg)` em `dA/dt` e `+ rate × A × f(Pos, Neg)` em `dB/dt`.
- **Autoestímulo:** `A +→ A` contribui com `+ rate × A × f(Pos, Neg)` em `dA/dt`.
- **Morte/decaimento:** `A −→ A` contribui com `− rate × A × f(Pos, Neg)` em `dA/dt`.

O fator dos moduladores é:

```text
f(Pos, Neg) = produto(Pos) × produto(1 / (1 + K_X × X), para X em Neg)
```

As expressões são montadas simbolicamente com SymPy e simplificadas antes de serem apresentadas ou exportadas.

## Análise de nocaute

O nocaute de uma variável `X` representa sua remoção do sistema. O procedimento implementado:

1. Remove o vértice `X`.
2. Remove as arestas que saem de `X`.
3. Remove interações em que `X` aparece como modulador positivo, pois sua influência estimuladora deixa de existir.
4. Quando `X` aparece como modulador negativo, retira esse modulador da interação, eliminando sua inibição.
5. Remove as arestas que chegam a `X`. Para uma aresta de diferenciação que produziria `X`, mantém o consumo da variável de origem, convertendo esse efeito em decaimento próprio.
6. Simula o modelo reduzido e compara suas trajetórias com as do modelo original.

O impacto do nocaute é calculado pela média do erro relativo acumulado ao longo do tempo para as variáveis do modelo. A integração numérica dessa diferença é feita pelo método dos trapézios. A variável removida também participa da comparação, com trajetória igual a zero no modelo nocauteado.

A análise gera gráficos com as trajetórias de referência e de nocaute, além de um gráfico que compara o impacto de cada variável.

## Análise de ciclos e centralidade

### Ciclos de realimentação

O comando `cycles` procura ciclos direcionados na rede e classifica o sinal do ciclo pelo produto dos sinais das interações percorridas:

- **Ciclo positivo:** produto dos sinais positivo.
- **Ciclo negativo:** produto dos sinais negativo.

A busca considera ciclos de até cinco arestas e também pode incluir as relações representadas pelos moduladores: moduladores positivos são tratados como influências positivas; moduladores negativos, como influências de sinal oposto ao da interação modulada.

Além dos ciclos, o comando apresenta uma análise estrutural das variáveis, incluindo a presença de termos independentes da própria variável, a divisibilidade da equação por essa variável e os ciclos positivos associados.

### Centralidade – Influência de Sinal

O comando `cent` calcula a métrica de Influência de Sinal implementada no programa. A construção considera as taxas das arestas como pesos e os sinais das interações. Os moduladores também são representados como influências sobre o destino da interação.

Na implementação atual, as matrizes de influência positiva e negativa são processadas separadamente por séries de Katz truncadas em 12 comprimentos de caminho. O fator de atenuação é calculado a partir do raio espectral da matriz de pesos absolutos, com fator `0.85`.

São apresentados três indicadores:

- **IS (Influência de Sinal):** soma das influências positivas e negativas propagadas a partir do vértice.
- **Polaridade (`pol`):** indica a predominância de influência positiva ou negativa exercida pelo vértice.
- **Receptividade (`REC`):** indica o quanto o vértice recebe influência dos demais.

A métrica é uma medida estrutural definida para este trabalho e deve ser interpretada em conjunto com as equações e as simulações do modelo.

## Arquivos gerados

Os arquivos são salvos no diretório passado em `--out`. Ao executar `all` ou `all-dir`, cada modelo recebe uma subpasta própria quando processado em lote.

| Arquivo | Conteúdo |
|---|---|
| `modelo_gerado.py` | Código Python autônomo com as EDOs compiladas. |
| `simulacao.csv` | Valores simulados ao longo do tempo, com uma coluna para o tempo e uma para cada variável. |
| `simulacao.png` | Gráfico da evolução temporal das variáveis. |
| `referencia.csv` | Trajetórias da simulação original utilizadas na comparação dos nocautes. |
| `knockout_<variavel>.png` | Comparação entre a simulação de referência e o nocaute da variável indicada. |
| `knockout_impacto.png` | Gráfico comparativo do impacto dos nocautes. |

A escala vertical dos gráficos de simulação é ajustada automaticamente para escala logarítmica quando a variação dos valores positivos é muito grande.

---

## Observações

- Os valores iniciais, parâmetros cinéticos e moduladores utilizados dependem do arquivo JSON de entrada.
- O tempo final padrão é `100.0`; para reproduzir as simulações do relatório, pode-se informar `--tf 120`.
- A pasta de saída pode ser alterada com `--out`.
- Para adicionar um novo modelo, crie um arquivo `.json` seguindo a estrutura descrita nesta documentação e execute o comando desejado apontando para esse arquivo.
