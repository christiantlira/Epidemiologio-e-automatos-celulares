# Registro de Prompts de IA

Este documento reúne os prompts de inteligência artificial efetivamente utilizados no desenvolvimento do projeto de entrega única para as disciplinas de **Epidemiologia Computacional** e **Autômatos Celulares** (simulação de Influenza em população fechada com modelo SIR determinístico, Autômato Celular 2D e análise da dimensão fractal de Kolmogorov).

---

## 1. Implementação do código em Python (`simulacao.py`)

> Atue como um especialista em epidemiologia computacional e autômatos celulares. Implemente um script único em Python chamado simulacao.py, totalmente reprodutível.
>
> Use exatamente estas especificações:
> 1. Fenômeno e modelo base: Influenza em população fechada com modelo compartimental SIR determinístico sem demografia (Keeling & Rohani, 2008, Seção 2.1.1 e caso do internato inglês de 1978), usando beta = 1.66 dia^-1, 1/gamma = 2.2 dias (gamma = 1/2.2), R0 = 3.65, integrados por scipy.integrate.solve_ivp (método RK45).
> 2. Autômato Celular 2D estocástico: grade 28x28 (784 células) com estados S (0), I (1), R (2) e V (3, vacinado), vizinhança de von Neumann (4 vizinhos), condições de contorno periódicas, 20 rodadas independentes com sementes fixas (seed 0..19), iniciando com 3 células I e o restante S no cenário base. Defina explicitamente as probabilidades de infecção por vizinho infectado e recuperação por passo de tempo, e valide a conservação populacional.
> 3. Métrica fractal (Schiff, 2008, Seção 1.5.1): Dimensão de Kolmogorov (box-counting, D_K = inclinação da regressão linear de log(N(b)) vs. log(1/b)) usando caixas de tamanho b in [1, 2, 4, 7] sobre a matriz binária de células infectadas (I) nos instantes de início, pico e declínio. Calcule R^2 e trate com segurança instantes com poucas ou zero células I (registrando NaN ou 0 conforme o caso, sem crash).
> 4. Intervenção: cenário base (0% vacinados) versus cenário de vacinação inicial de 20% das células S escolhidas aleatoriamente no instante t = 0, mantendo os mesmos parâmetros beta e gamma.
> 5. Saídas automáticas na pasta resultados/:
>    - resultados/fig1_curvas_sir_ac.png
>    - resultados/fig2_mapas_espaciais.png
>    - resultados/fig3_box_counting.png
>    - resultados/fig4_vacinacao.png
>    - resultados/resumo_metricas.csv
> 6. Gere também o conteúdo exato do arquivo requirements.txt em um bloco separado e o comando exato de execução no terminal.

---

## 2. Redação do artigo científico (*Scientific Reports* / Nature)

> Redija um artigo científico completo em português, em código LaTeX pronto para Overleaf, seguindo o modelo Nature Scientific Reports (resumo corrido sem subtítulos de até 200 palavras, Introdução, Resultados, Discussão, Métodos, Disponibilidade de código e dados, Declaração de uso de IA, Referências), com extensão final entre 3 e 5 páginas (dentro do limite de 2 a 6 páginas).
>
> Baseie-se estritamente nestas escolhas e nos resultados reais do CSV abaixo:
> - Modelo: SIR determinístico sem demografia (Keeling & Rohani, 2008) + AC 2D 28x28 com vizinhança de von Neumann (4 vizinhos), 20 rodadas, intervenção de vacinação inicial de 20%.
> - Métrica fractal: Dimensão de Kolmogorov (box-counting, D_K) conforme Schiff (2008).
> - Repositório GitHub (código, artigo e registro de prompts): https://github.com/christiantlira/Epidemiologio-e-automatos-celulares
> - Caminho do prompt de IA no repositório: https://github.com/christiantlira/Epidemiologio-e-automatos-celulares/blob/main/Prompts.md
>
> Resultados reais (resultados/resumo_metricas.csv):
> (Coloquei o .csv gerado pelo projeto junto ao prompt)
>
> Regras:
> - Explique claramente por que simulacao.py é relevante e para que ele serve.
> - Não invente valores numéricos, DOIs ou métricas ausentes no CSV.
> - Referencie exatamente fig1_curvas_sir_ac.png, fig2_mapas_espaciais.png, fig3_box_counting.png e fig4_vacinacao.png.
> - Inclua na Discussão uma subseção de Limitações (grade 28x28 para box-counting, população fechada e parâmetros fixos) e cite Keeling & Rohani (2008), Schiff (2008) e o surto do internato inglês (BMJ, 1978).

---

## Declaração de uso de IA

A inteligência artificial (Claude, Anthropic) foi utilizada exclusivamente nas duas etapas acima: geração inicial do código Python e rascunho em LaTeX do artigo científico. A execução do código, conferência dos arquivos gerados na pasta `resultados/`, validação das referências e responsabilidade pelo conteúdo final são integrais do(a) autor(a). Uma terceira etapa planejada de auditoria automática via prompt não foi executada devido ao limite de créditos da ferramenta.
