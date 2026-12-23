# Estrutura espacial na propagação de influenza em população fechada: modelo SIR determinístico vs. autômato celular estocástico

Projeto desenvolvido para entrega conjunta das disciplinas de **Epidemiologia Computacional** e **Autômatos Celulares** (UFRPE, 2026).

O repositório compara a dinâmica de um surto agudo de influenza em população fechada (inspirado no internato no norte da Inglaterra de 1978, Keeling & Rohani, 2008) sob duas abordagens:
1. **Modelo compartimental SIR determinístico** (equações diferenciais ordinárias sem demografia).
2. **Autômato Celular (AC) 2D estocástico** em grade 28x28 com vizinhança de von Neumann e análise da **Dimensão de Kolmogorov (box-counting, D_K)** (Schiff, 2008).

## 1. Estrutura do Repositório

| Caminho | Descrição |
| :--- | :--- |
| `simulacao.py` | Script principal que integra o SIR, executa o AC 2D (20 rodadas), verifica conservação populacional, calcula D_K e R^2 e gera as figuras/CSV. |
| `requirements.txt` | Bibliotecas Python necessárias para reproduzir os experimentos. |
| `resultados/` | Figuras (`fig1` a `fig4`) e tabela numérica (`resumo_metricas.csv`) geradas automaticamente. |
| `artigo/` | Código-fonte em LaTeX e versão final em PDF (`Artigo.pdf` e `Artigo.tex`). |
| `Prompts.md` | Registro dos prompts de inteligência artificial utilizados no apoio ao desenvolvimento. |

## 2. Metodologia Resumida

- **Parâmetros epidemiológicos:** beta = 1,66 dia^-1, gamma = 1/2,2 dia^-1 (1/gamma = 2,2 dias), R0 ≈ 3,65 (referente ao SIR homogêneo), N = 784 e I(0) = 3.
- **Integração numérica (SIR):** `scipy.integrate.solve_ivp` (método RK45).
- **Autômato Celular 2D:** grade 28x28 (784 células), estados S, I, R e V (R e V absorventes), vizinhança de von Neumann (4 vizinhos), contorno periódico, atualização síncrona com passo Δt = 0,25 dia e 20 sementes fixas (0 a 19).
  - Probabilidade de infecção por vizinho infectado: p = 1 - exp(-beta * Δt / 4) ≈ 0,0986; para k vizinhos infectados, P(S→I) = 1 - (1 - p)^k.
  - Probabilidade de recuperação por passo: q = 1 - exp(-gamma * Δt) ≈ 0,1074.
- **Cenários comparados:**
  - *Base:* 0% de vacinação inicial (3 infectados iniciais).
  - *Intervenção:* vacinação inicial aleatória de 20% das 781 células suscetíveis (156 indivíduos) em t = 0.
- **Métrica fractal:** Dimensão de Kolmogorov (D_K) por *box-counting* com caixas b ∈ {1, 2, 4, 7} nos instantes de início (t = 0), pico (primeiro máximo de I) e declínio (primeiro instante posterior com I <= pico/2).

## 3. Como Reproduzir os Experimentos

1. Clone o repositório:
   ```bash
   git clone [https://github.com/christiantlira/Epidemiologio-e-automatos-celulares.git](https://github.com/christiantlira/Epidemiologio-e-automatos-celulares.git)
   cd Epidemiologio-e-automatos-celulares
   ```
2. Instale as dependências:
   ```bash
   pip install -r requirements.txt
   ```
3. Execute a simulação:
   ```bash
   python simulacao.py
   ```

Ao final da execução, as quatro figuras e o arquivo `resultados/resumo_metricas.csv` serão gerados/atualizados automaticamente.

## 4. Resultados Gerados

- `resultados/fig1_curvas_sir_ac.png`: Cenário base — curvas S, I e R no SIR (RK45) vs. média e percentis 10–90 das 20 rodadas do AC 2D.
- `resultados/fig2_mapas_espaciais.png`: Mapas espaciais da semente representativa (semente 15) no início, pico e declínio, com e sem vacinação.
- `resultados/fig3_box_counting.png`: Regressões log-log de *box-counting* (D_K e R^2) para a semente 15 no cenário base.
- `resultados/fig4_vacinacao.png`: Efeito da vacinação inicial de 20% sobre infectados no tempo e distribuição da taxa de ataque nas 20 rodadas do AC.
- `resultados/resumo_metricas.csv`: Tabela consolidada com pico de I, tempo do pico, taxa de ataque (%), duração, D_K e R^2.

## 5. Referências Principais

- Keeling, M. J., & Rohani, P. *Modeling Infectious Diseases in Humans and Animals* (Princeton University Press, 2008).
- Anonymous. Influenza in a boarding school. *Br. Med. J.* 1, 587 (1978).
- Schiff, J. L. *Cellular Automata: A Discrete View of the World* (Wiley-Interscience, 2008).
