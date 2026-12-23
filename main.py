#!/usr/bin/env python3
"""
Influenza em população fechada: SIR determinístico x autômato celular (AC) 2D.

Referências: Keeling & Rohani (2008), seção 2.1.1 (SIR sem demografia; surto no
internato inglês de 1978); Schiff (2008), seção 1.5.1 (dimensão por box-counting).

Regras do AC (atualização síncrona, passo DT):
  S -> I com probabilidade 1 - (1 - p)^k, k = vizinhos I (von Neumann, 0..4),
          p = 1 - exp(-BETA*DT/4)
  I -> R com probabilidade q = 1 - exp(-GAMMA*DT)
  R e V são absorventes.
BETA é dividido pelos 4 vizinhos para preservar a taxa total de contato do SIR
quando todos os vizinhos são suscetíveis.

Execução:  python simulacao.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------- parâmetros
BETA = 1.66                  # dia^-1
GAMMA = 1.0 / 2.2            # dia^-1
R0 = BETA / GAMMA            # 3.652

L = 28
N = L * L                    # 784
I0 = 3
SEEDS = range(20)
DT = 0.25                    # dia
T_MAX = 200.0                # dia
N_PASSOS = int(round(T_MAX / DT))
TEMPO = np.arange(N_PASSOS + 1) * DT

P_VIZINHO = 1.0 - np.exp(-BETA * DT / 4.0)
P_RECUP = 1.0 - np.exp(-GAMMA * DT)

S, I, R, V = 0, 1, 2, 3
CAIXAS = (1, 2, 4, 7)
CENARIOS = {"base": 0.0, "vacinacao_20": 0.20}
NOMES = {"base": "Base (0%)", "vacinacao_20": "Vacinação (20%)"}
CORES = {"base": "tab:red", "vacinacao_20": "tab:blue"}
INSTANTES = ("inicio", "pico", "declinio")
ROTULOS = {"inicio": "Início", "pico": "Pico", "declinio": "Declínio"}
SAIDA = Path(__file__).resolve().parent / "resultados"


# ------------------------------------------------------------------------ SIR
def n_vacinados(fracao):
    return int(round(fracao * (N - I0)))


def resolver_sir(fracao_vac):
    """SIR em frações de N; vacinados ficam fora de S e não transmitem."""
    s0 = (N - I0 - n_vacinados(fracao_vac)) / N
    y0 = [s0, I0 / N, 0.0]

    def rhs(_t, y):
        s, i, _r = y
        return [-BETA * s * i, BETA * s * i - GAMMA * i, GAMMA * i]

    sol = solve_ivp(rhs, (0.0, T_MAX), y0, method="RK45", t_eval=TEMPO,
                    rtol=1e-9, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    total = sol.y.sum(axis=0)
    if not np.allclose(total, sum(y0), atol=1e-8):
        raise RuntimeError("SIR: população não conservada.")
    return sol.y * N          # linhas: S, I, R (indivíduos)


# ------------------------------------------------------------------------- AC
def grade_inicial(seed, fracao_vac):
    """Os 3 focos são os mesmos nos dois cenários para uma mesma semente."""
    grade = np.full(N, S, dtype=np.int8)
    rng_focos = np.random.default_rng([seed, 0])
    grade[rng_focos.choice(N, size=I0, replace=False)] = I
    n_vac = n_vacinados(fracao_vac)
    if n_vac:
        rng_vac = np.random.default_rng([seed, 1])
        grade[rng_vac.choice(np.flatnonzero(grade == S), n_vac, replace=False)] = V
    return grade.reshape(L, L)


def vizinhos_infectados(grade):
    inf = (grade == I).astype(np.int8)
    return sum(np.roll(inf, d, axis=e) for e in (0, 1) for d in (-1, 1))


def simular_ac(seed, fracao_vac):
    """Retorna o histórico de grades (passos x L x L) e as contagens S,I,R,V."""
    grade = grade_inicial(seed, fracao_vac)
    # Números aleatórios comuns: a mesma sequência nos dois cenários.
    rng = np.random.default_rng([seed, 2])
    historico = np.empty((N_PASSOS + 1, L, L), dtype=np.int8)
    historico[0] = grade

    for t in range(1, N_PASSOS + 1):
        u_inf = rng.random((L, L))
        u_rec = rng.random((L, L))
        p_inf = 1.0 - (1.0 - P_VIZINHO) ** vizinhos_infectados(grade)
        infecta = (grade == S) & (u_inf < p_inf)
        recupera = (grade == I) & (u_rec < P_RECUP)
        grade = grade.copy()
        grade[infecta] = I
        grade[recupera] = R
        historico[t] = grade

    contagens = np.stack([(historico == e).sum(axis=(1, 2)) for e in (S, I, R, V)])
    validar(contagens, n_vacinados(fracao_vac))
    return historico, contagens


def validar(contagens, n_vac):
    s, i, r, v = contagens
    if not np.all(s + i + r + v == N):
        raise RuntimeError("AC: S+I+R+V != N.")
    if not np.all(v == n_vac):
        raise RuntimeError("AC: número de vacinados mudou.")
    if np.any(np.diff(s) > 0) or np.any(np.diff(r) < 0):
        raise RuntimeError("AC: transição de estado inválida.")
    if i[-1] != 0:
        raise RuntimeError("AC: epidemia ativa em T_MAX; aumente T_MAX.")


# --------------------------------------------------------------- box-counting
def contar_caixas(matriz, b):
    """Número de caixas b x b com ao menos uma célula ocupada."""
    n = matriz.shape[0] // b
    blocos = matriz[: n * b, : n * b].reshape(n, b, n, b)
    return int(blocos.any(axis=(1, 3)).sum())


def box_counting(matriz):
    """Retorna D_K, R², intercepto e N(b). Sem células I: NaN."""
    contagens = np.array([contar_caixas(matriz, b) for b in CAIXAS])
    if not matriz.any():
        return np.nan, np.nan, np.nan, contagens
    x = np.log(1.0 / np.array(CAIXAS, dtype=float))
    y = np.log(contagens)
    if np.all(contagens == contagens[0]):
        # Reta horizontal (ex.: uma única célula): D = 0, R² indefinido.
        return 0.0, np.nan, float(y[0]), contagens
    d, c = np.polyfit(x, y, 1)
    r2 = 1.0 - np.sum((y - (d * x + c)) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(d), float(r2), float(c), contagens


def instantes_chave(curva_i):
    """Início: t=0. Pico: 1º máximo. Declínio: 1º passo pós-pico com I <= pico/2."""
    pico = int(np.argmax(curva_i))
    apos = np.flatnonzero(curva_i[pico + 1:] <= curva_i[pico] / 2.0)
    declinio = pico + 1 + int(apos[0]) if apos.size else len(curva_i) - 1
    return {"inicio": 0, "pico": pico, "declinio": declinio}


# ------------------------------------------------------------------- métricas
def metricas_ac(cenario, seed, historico, contagens):
    _s, i, r, v = contagens
    linha = {
        "modelo": "AC", "cenario": cenario, "seed": seed,
        "vacinados": int(v[0]), "pico_I": int(i.max()),
        "t_pico_dias": float(TEMPO[np.argmax(i)]),
        "total_infectados": int(r[-1]), "taxa_ataque": r[-1] / N,
        "duracao_dias": float(TEMPO[np.argmax(i == 0)]),
    }
    for nome, t in instantes_chave(i).items():
        d, r2, _c, _nb = box_counting(historico[t] == I)
        linha.update({f"t_{nome}_dias": float(TEMPO[t]), f"nI_{nome}": int(i[t]),
                      f"DK_{nome}": d, f"R2_{nome}": r2})
    return linha


def tabela_metricas(linhas, sir):
    df = pd.DataFrame(linhas)
    extras = []
    for cenario in CENARIOS:
        sub = df[df.cenario == cenario].select_dtypes("number").drop(columns="seed")
        # média e desvio ignoram NaN
        for rotulo, valores in (("media", sub.mean()), ("desvio_padrao", sub.std())):
            extras.append({"modelo": "AC", "cenario": cenario, "seed": rotulo,
                           **valores.to_dict()})
        _s, i, r = sir[cenario]
        extras.append({
            "modelo": "SIR_EDO", "cenario": cenario,
            "vacinados": n_vacinados(CENARIOS[cenario]), "pico_I": i.max(),
            "t_pico_dias": TEMPO[np.argmax(i)], "total_infectados": r[-1] + i[-1],
            "taxa_ataque": (r[-1] + i[-1]) / N,
        })
    return pd.concat([df, pd.DataFrame(extras)], ignore_index=True)


# -------------------------------------------------------------------- figuras
def salvar(fig, nome):
    fig.savefig(SAIDA / nome, dpi=150)
    plt.close(fig)


def faixa(ax, curvas, cor, rotulo):
    ax.plot(TEMPO, curvas.mean(axis=0), color=cor, label=f"{rotulo} (média)")
    ax.fill_between(TEMPO, *np.percentile(curvas, [10, 90], axis=0),
                    color=cor, alpha=0.2, label="percentis 10–90")


def limite_tempo(ac):
    fim = max(TEMPO[np.argmax(c[1] == 0)] for runs in ac.values() for _h, c in runs)
    return max(30.0, float(fim))


def fig_curvas(sir, ac, t_lim):
    fig, eixos = plt.subplots(1, 3, figsize=(15, 4.2), layout="constrained")
    contagens = np.stack([c for _h, c in ac["base"]])
    for k, (ax, nome) in enumerate(zip(eixos, ("Suscetíveis", "Infectados",
                                               "Recuperados"))):
        faixa(ax, contagens[:, k], "tab:red", "AC")
        ax.plot(TEMPO, sir["base"][k], "k--", label="SIR (RK45)")
        ax.set(title=nome, xlabel="dias", ylabel="indivíduos", xlim=(0, t_lim))
    eixos[1].legend()
    fig.suptitle(f"Cenário base: SIR x AC (20 rodadas), R0 = {R0:.2f}")
    salvar(fig, "fig1_curvas_sir_ac.png")


def fig_mapas(ac, seed):
    cmap = ListedColormap(["#eeeeee", "#d62728", "#2ca02c", "#1f77b4"])
    norma = BoundaryNorm(np.arange(-0.5, 4), cmap.N)
    fig, eixos = plt.subplots(2, 3, figsize=(11, 7.8), layout="constrained")
    for linha, cenario in zip(eixos, CENARIOS):
        historico, contagens = ac[cenario][seed]
        for ax, (nome, t) in zip(linha, instantes_chave(contagens[1]).items()):
            ax.imshow(historico[t], cmap=cmap, norm=norma, interpolation="nearest")
            ax.set_title(f"{NOMES[cenario]} – {ROTULOS[nome]}\n"
                         f"t = {TEMPO[t]:.2f} d, I = {contagens[1, t]}")
            ax.set(xticks=[], yticks=[])
    fig.legend(handles=[Patch(color=cmap(k), label=n) for k, n in
                        enumerate("SIRV")], loc="outside lower center", ncol=4)
    fig.suptitle(f"Mapas espaciais (semente representativa: {seed})")
    salvar(fig, "fig2_mapas_espaciais.png")


def fig_box(ac, seed):
    historico, contagens = ac["base"][seed]
    fig, eixos = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    x = np.log(1.0 / np.array(CAIXAS, dtype=float))
    for ax, (nome, t) in zip(eixos, instantes_chave(contagens[1]).items()):
        d, r2, c, nb = box_counting(historico[t] == I)
        if np.isnan(d):
            ax.text(0.5, 0.5, "sem células I", ha="center", transform=ax.transAxes)
        else:
            ax.plot(x, np.log(nb), "o", color="tab:red")
            ax.plot(x, d * x + c, "k--")
        ax.set(title=f"{ROTULOS[nome]} (I = {contagens[1, t]})\n"
                     f"$D_K$ = {d:.3f}, $R^2$ = {r2:.3f}",
               xlabel="log(1/b)", ylabel="log N(b)")
    fig.suptitle(f"Box-counting, cenário base (semente {seed})")
    salvar(fig, "fig3_box_counting.png")


def fig_vacinacao(sir, ac, df, t_lim):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for cenario in CENARIOS:
        curvas = np.stack([c[1] for _h, c in ac[cenario]])
        faixa(a, curvas, CORES[cenario], f"AC {NOMES[cenario]}")
        a.plot(TEMPO, sir[cenario][1], "--", color=CORES[cenario],
               label=f"SIR {NOMES[cenario]}")
    a.set(title="Infectados ao longo do tempo", xlabel="dias",
          ylabel="indivíduos", xlim=(0, t_lim))
    a.legend(fontsize=8)

    por_seed = df[(df.modelo == "AC") & df.seed.isin(list(SEEDS))]
    dados = [por_seed[por_seed.cenario == c].taxa_ataque.to_numpy(float)
             for c in CENARIOS]
    b.boxplot(dados)
    for pos, valores in enumerate(dados, start=1):
        b.plot(np.full(len(valores), pos), valores, "o", alpha=0.4, color="gray")
    b.set_xticks([1, 2], [NOMES[c] for c in CENARIOS])
    b.set(title="Taxa de ataque no AC (20 sementes)",
          ylabel="infectados acumulados / N")
    salvar(fig, "fig4_vacinacao.png")


# ----------------------------------------------------------------------- main
def main():
    SAIDA.mkdir(exist_ok=True)
    sir = {c: resolver_sir(f) for c, f in CENARIOS.items()}
    ac = {c: [simular_ac(s, f) for s in SEEDS] for c, f in CENARIOS.items()}
    linhas = [metricas_ac(c, s, *ac[c][s]) for c in CENARIOS for s in SEEDS]
    df = tabela_metricas(linhas, sir)
    df.to_csv(SAIDA / "resumo_metricas.csv", index=False,
              float_format="%.6f", na_rep="NaN")

    # Semente representativa: taxa de ataque base mais próxima da mediana.
    ataques = np.array([ac["base"][s][1][2, -1] for s in SEEDS])
    seed_rep = int(np.argmin(np.abs(ataques - np.median(ataques))))

    t_lim = limite_tempo(ac)
    fig_curvas(sir, ac, t_lim)
    fig_mapas(ac, seed_rep)
    fig_box(ac, seed_rep)
    fig_vacinacao(sir, ac, df, t_lim)

    print(f"R0 = {R0:.3f} | DT = {DT} d | p_vizinho = {P_VIZINHO:.5f} | "
          f"p_recup = {P_RECUP:.5f}")
    print("Conservação populacional: OK (todas as rodadas e passos)")
    resumo = df[(df.seed == "media") | (df.modelo == "SIR_EDO")]
    colunas = ["modelo", "cenario", "pico_I", "t_pico_dias", "taxa_ataque",
               "DK_inicio", "DK_pico", "DK_declinio"]
    print(resumo[colunas].to_string(index=False))
    print(f"Arquivos salvos em: {SAIDA}")


if __name__ == "__main__":
    main()