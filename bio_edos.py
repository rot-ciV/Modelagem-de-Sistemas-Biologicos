#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
bio_edos.py
===========
Gerador automatico de EDOs a partir de grafos biologicos direcionados e
assinados (signed graphs).

Funcionalidades:
  * le um grafo em JSON (variaveis, arestas com type/rate/pos/neg);
  * gera as EDOs SIMBOLICAMENTE (sympy) e imprime texto + LaTeX;
  * gera um arquivo .py autonomo com o sistema pronto para simular
    (compativel com ode_system(t, u, constants) do codigo_runge_kutta4.py);
  * simula (scipy.integrate.solve_ivp) e plota;
  * faz o NOCAUTE de cada populacao e mede o impacto;
  * metrica de centralidade/influencia para redes assinadas;
  * enumera ciclos de realimentacao positivos/negativos;
  * classificacao estrutural (fonte, autolimitacao, tendencia).

Uso:
    python bio_edos.py eq      models/ex1_transicao.json
    python bio_edos.py code    models/ex1_transicao.json -o out/ex1_model.py
    python bio_edos.py sim     models/ex1_transicao.json --tf 60 --out out/ex1
    python bio_edos.py knock   models/ex1_transicao.json --tf 60 --out out/ex1
    python bio_edos.py cycles  models/ex1_transicao.json
    python bio_edos.py cent    models/ex1_transicao.json
    python bio_edos.py all     models/ex1_transicao.json --out out/ex1
    python bio_edos.py all-dir models --out out
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from dataclasses import dataclass

import numpy as np
import sympy as sp
from sympy.printing.pycode import pycode

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

TRAPZ = getattr(np, "trapezoid", None) or np.trapz

# --------------------------------------------------------------------------
# 1. Tipos de aresta (secao 2.2 do enunciado)
# --------------------------------------------------------------------------
EDGE_TYPES = ("plus", "minus", "diff", "auto_plus", "auto_minus")

TYPE_SIGN = {"plus": +1, "diff": +1, "auto_plus": +1,
             "minus": -1, "auto_minus": -1}

TYPE_DESC = {
    "plus":       "A +-> B   estimulo direto (A nao e consumido)",
    "minus":      "A --> B   inibicao direta (massa-acao)",
    "diff":       "A -+> B   diferenciacao (consome A, produz B)",
    "auto_plus":  "A +-> A   auto-estimulo / proliferacao",
    "auto_minus": "A --> A   morte / degradacao",
}

ALIASES = {
    "+": "plus", "positive": "plus",
    "-": "minus", "negative": "minus",
    "-+": "diff", "+-": "diff", "dif": "diff",
    "diferenciacao": "diff", "differentiation": "diff",
    "auto+": "auto_plus", "self_plus": "auto_plus", "autocatalysis": "auto_plus",
    "auto-": "auto_minus", "self_minus": "auto_minus", "death": "auto_minus",
}

COLORS = ["tab:blue", "tab:orange", "tab:green", "tab:red",
          "tab:purple", "tab:brown", "tab:pink", "tab:gray"]


# --------------------------------------------------------------------------
# 2. Leitura / normalizacao do JSON
# --------------------------------------------------------------------------
def normalize_model(m: dict) -> dict:
    m = json.loads(json.dumps(m))            # copia profunda
    m.setdefault("name", "modelo_sem_nome")
    m.setdefault("parameters", {})
    m.setdefault("description", "")

    ids = [v["id"] for v in m["variables"]]
    if len(set(ids)) != len(ids):
        raise ValueError("ids de variaveis repetidos")
    clash = set(ids) & set(m["parameters"])
    if clash:
        raise ValueError(f"nome usado como variavel e parametro: {clash}")

    for v in m["variables"]:
        v.setdefault("initial", 1.0)
        v.setdefault("label", v["id"])

    for e in m["edges"]:
        t = str(e.get("type", "+")).strip().lower()
        e["type"] = ALIASES.get(t, t)
        if e["type"] not in EDGE_TYPES:
            raise ValueError(f"tipo de aresta desconhecido: {e.get('type')!r}")
        if e["from"] not in ids or e["to"] not in ids:
            raise ValueError(f"aresta aponta para variavel inexistente: {e}")
        # auto-relacoes viram auto_plus / auto_minus
        if e["from"] == e["to"]:
            if e["type"] == "plus":
                e["type"] = "auto_plus"
            elif e["type"] == "minus":
                e["type"] = "auto_minus"
            elif e["type"] == "diff":
                raise ValueError("diferenciacao de A em A nao faz sentido")
        e.setdefault("pos", [])
        e.setdefault("neg", [])
    return m


def load_model(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        return normalize_model(json.load(f))


def remove_variable(model: dict, var: str) -> dict:
    """Remove a variavel (nocaute): apaga no e todas as arestas que o tocam."""
    m = json.loads(json.dumps(model))
    m["variables"] = [v for v in m["variables"] if v["id"] != var]
    m["edges"] = [
        e for e in m["edges"]
        if e["from"] != var and e["to"] != var
        and var not in e.get("pos", []) and var not in e.get("neg", [])
    ]
    return m


# --------------------------------------------------------------------------
# 3. Compilacao: JSON -> expressoes simbolicas
# --------------------------------------------------------------------------
@dataclass
class Compiled:
    model: dict
    var_ids: list
    vsym: dict
    psym: dict
    pval: dict
    porder: list
    exprs: dict          # var -> expressao sympy de dvar/dt
    terms: dict          # var -> [(descricao, termo)]


def _rate_expr(rate, psym, pval):
    if isinstance(rate, (int, float)):
        return sp.Float(rate)
    if rate not in psym:
        raise KeyError(f"parametro '{rate}' nao definido em 'parameters'")
    return psym[rate]


def compile_model(model: dict) -> Compiled:
    var_ids = [v["id"] for v in model["variables"]]
    vsym = {k: sp.Symbol(k) for k in var_ids}

    psym, pval = {}, {}
    for k, val in model["parameters"].items():
        psym[k] = sp.Symbol(k)
        pval[k] = float(val)

    exprs = {k: sp.Integer(0) for k in var_ids}
    terms = {k: [] for k in var_ids}

    for e in model["edges"]:
        u, w, t = e["from"], e["to"], e["type"]
        rate = _rate_expr(e["rate"], psym, pval)

        # f(Pos, Neg)
        mod = sp.Integer(1)
        mdesc = ""
        for x in e.get("pos", []):
            mod *= vsym[x]
            mdesc += f"*{x}"
        for x in e.get("neg", []):
            kname = f"K_{x}"
            if kname not in psym:                 # cria com default 1.0
                psym[kname] = sp.Symbol(kname)
                pval[kname] = float(model["parameters"].get(kname, 1.0))
            mod *= 1 / (1 + psym[kname] * vsym[x])
            mdesc += f"/(1+{kname}*{x})"

        if t == "plus":
            term = rate * vsym[u] * mod
            exprs[w] += term
            terms[w].append((f"{u} +-> {w}", term))
        elif t == "minus":
            term = -rate * vsym[u] * vsym[w] * mod
            exprs[w] += term
            terms[w].append((f"{u} --> {w}", term))
        elif t == "diff":
            term = rate * vsym[u] * mod
            exprs[w] += term
            exprs[u] -= term
            terms[w].append((f"{u} -+> {w} (producao)", term))
            terms[u].append((f"{u} -+> {w} (consumo)", -term))
        elif t == "auto_plus":
            term = rate * vsym[u] * mod
            exprs[u] += term
            terms[u].append((f"{u} +-> {u}", term))
        elif t == "auto_minus":
            term = -rate * vsym[u] * mod
            exprs[u] += term
            terms[u].append((f"{u} --> {u}", term))

    porder = list(psym.keys())
    return Compiled(model, var_ids, vsym, psym, pval, porder, exprs, terms)


# --------------------------------------------------------------------------
# 4. Impressao das equacoes
# --------------------------------------------------------------------------
def print_equations(comp: Compiled, latex: bool = False):
    print(f"\n=== {comp.model['name']} ===")
    if comp.model.get("description"):
        print(comp.model["description"])
    print()
    for v in comp.var_ids:
        rhs = sp.simplify(comp.exprs[v])
        if rhs == 0:
            rhs = sp.Integer(0)
        print(f"d{v}/dt = {rhs}")
    if latex:
        print("\n% --- LaTeX ---")
        for v in comp.var_ids:
            print(f"\\frac{{d{v}}}{{dt}} &= {sp.latex(sp.simplify(comp.exprs[v]))} \\\\")
    print("\nProveniencia dos termos:")
    for v in comp.var_ids:
        for desc, term in comp.terms[v]:
            print(f"   d{v}/dt  <-  {desc:32s} : {term}")
    print()


# --------------------------------------------------------------------------
# 5. Geracao de codigo Python autonomo
# --------------------------------------------------------------------------
def generate_python(comp: Compiled, path: str):
    ids = comp.var_ids
    L = []
    w = L.append
    w('"""')
    w("Sistema de EDOs gerado AUTOMATICAMENTE por bio_edos.py.")
    w(f"Modelo: {comp.model['name']}")
    w("Nao edite a mao: altere o JSON e regenere.")
    w('"""')
    w("import numpy as np")
    w("")
    w(f"MODEL_NAME = {comp.model['name']!r}")
    w(f"VARIABLES  = {ids!r}")
    w(f"PARAMETERS = {[(k, float(comp.pval[k])) for k in comp.porder]!r}")
    w(f"INITIAL    = {[float(v['initial']) for v in comp.model['variables']]!r}")
    w("")
    w("")
    w("def system(t, y, *params):")
    w('    """Retorna dy/dt na ordem de VARIABLES."""')
    for i, v in enumerate(ids):
        w(f"    {v} = y[{i}]")
    for i, k in enumerate(comp.porder):
        w(f"    {k} = params[{i}]")
    w("")
    for v in ids:
        w(f"    d{v} = {pycode(sp.simplify(comp.exprs[v]))}")
    w("")
    w("    return np.array([" + ", ".join(f"d{v}" for v in ids) + "], dtype=float)")
    w("")
    w("")
    w("def ode_system(t, u, constants):")
    w('    """Assinatura compativel com codigo_runge_kutta4.py."""')
    w("    return system(t, u, *constants)")
    w("")
    w("")
    w('if __name__ == "__main__":')
    w("    from scipy.integrate import solve_ivp")
    w("    import matplotlib; matplotlib.use('Agg')")
    w("    import matplotlib.pyplot as plt")
    w("    p = [v for _, v in PARAMETERS]")
    w("    t_end = 100.0")
    w("    sol = solve_ivp(lambda tt, yy: system(tt, yy, *p), (0, t_end),")
    w("                    np.array(INITIAL, float),")
    w("                    t_eval=np.linspace(0, t_end, 2001), method='LSODA')")
    w("    for i, name in enumerate(VARIABLES):")
    w("        plt.plot(sol.t, sol.y[i], label=name)")
    w("    plt.xlabel('tempo'); plt.ylabel('populacao')")
    w("    plt.legend(); plt.grid(alpha=.3); plt.tight_layout()")
    w("    plt.savefig('simulacao.png', dpi=140)")
    w("    print('Figura salva em simulacao.png')")
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print(f"[ok] codigo gerado: {path}")


# --------------------------------------------------------------------------
# 6. Simulacao numerica
# --------------------------------------------------------------------------
def make_rhs(comp: Compiled):
    args = ([sp.Symbol("t")] + [comp.vsym[v] for v in comp.var_ids]
            + [comp.psym[k] for k in comp.porder])
    f = sp.lambdify(args, [comp.exprs[v] for v in comp.var_ids], modules=["numpy"])
    p = np.array([comp.pval[k] for k in comp.porder], float)

    def rhs(t, y):
        return np.asarray(f(t, *y, *p), dtype=float).reshape(-1)
    return rhs


def simulate(comp: Compiled, tfinal=100.0, dt=0.02, y0=None):
    rhs = make_rhs(comp)
    y0 = np.array(y0 if y0 is not None
                  else [float(v["initial"]) for v in comp.model["variables"]], float)
    teval = np.linspace(0.0, tfinal, int(round(tfinal / dt)) + 1)
    with np.errstate(all="ignore"):
        sol = solve_ivp(lambda tt, yy: rhs(tt, yy), (0.0, tfinal), y0,
                        t_eval=teval, method="LSODA", rtol=1e-7, atol=1e-9)
    if not sol.success:
        print(f"  [aviso] integrador: {sol.message}", file=sys.stderr)
    return sol.t, sol.y.T


# --------------------------------------------------------------------------
# 7. Graficos
# --------------------------------------------------------------------------
def _yscale(ax, Y):
    pos = Y[Y > 0]
    if pos.size and pos.max() / max(pos.min(), 1e-300) > 1e4:
        ax.set_yscale("log")


def plot_timeseries(t, Y, var_ids, title, path, logy="auto"):
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for i, v in enumerate(var_ids):
        ax.plot(t, Y[:, i], lw=2, label=v, color=COLORS[i % len(COLORS)])
    if logy is True or (logy == "auto" and _auto_log(Y)):
        ax.set_yscale("log")
    ax.set(xlabel="tempo", ylabel="populacao / concentracao", title=title)
    ax.grid(alpha=.3)
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(f"[ok] {path}")


def _auto_log(Y):
    pos = Y[Y > 0]
    if pos.size == 0:
        return False
    return (pos.max() / max(pos.min(), 1e-300)) > 1e4


def plot_knockout(t, Yref, Yko, var_ids, ko_var, path):
    n = len(var_ids)
    fig, axes = plt.subplots(n, 1, figsize=(9, 2.1 * n), sharex=True, squeeze=False)
    for i, v in enumerate(var_ids):
        ax = axes[i, 0]
        ax.plot(t, Yref[:, i], "--", color="0.55", lw=1.3, label="referencia")
        ax.plot(t, Yko[:, i], "-", color=COLORS[i % len(COLORS)], lw=2,
                label=f"nocaute de {ko_var}")
        ax.set_ylabel(v)
        ax.grid(alpha=.3)
    axes[0, 0].legend(loc="best", fontsize=8)
    axes[-1, 0].set_xlabel("tempo")
    fig.suptitle(f"Efeito do nocaute de {ko_var}", y=1.0)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_impact(names, values, path, title):
    order = np.argsort(values)[::-1]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar([names[i] for i in order], [values[i] for i in order],
           color=[COLORS[i % len(COLORS)] for i in order])
    ax.set(ylabel="impacto relativo do nocaute", title=title)
    ax.grid(alpha=.3, axis="y")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(f"[ok] {path}")


# --------------------------------------------------------------------------
# 8. Nocaute
# --------------------------------------------------------------------------
def knockout_analysis(comp: Compiled, tfinal=100.0, dt=0.02, outdir="out"):
    """Para cada variavel: roda o modelo sem ela e compara com a referencia."""
    os.makedirs(outdir, exist_ok=True)
    t, Yref = simulate(comp, tfinal, dt)
    ids = comp.var_ids
    np.savetxt(os.path.join(outdir, "referencia.csv"),
               np.column_stack([t, Yref]), delimiter=",",
               header="t," + ",".join(ids), comments="")

    impactos = {}
    for v in ids:
        sub = remove_variable(comp.model, v)
        if not sub["variables"]:
            continue
        csub = compile_model(sub)
        t2, Y2 = simulate(csub, tfinal, dt)
        # reexpande para a lista completa de variaveis (nocauteado = 0)
        Yfull = np.zeros((Y2.shape[0], len(ids)))
        for j, w in enumerate(sub["variables"]):
            Yfull[:, ids.index(w["id"])] = Y2[:, j]
        n = min(len(t), len(t2))
        num = TRAPZ(np.abs(Yref[:n] - Yfull[:n]), t[:n], axis=0)
        den = TRAPZ(np.abs(Yref[:n]), t[:n], axis=0) + 1e-12
        impactos[v] = float(np.mean(num / den))
        plot_knockout(t[:n], Yref[:n], Yfull[:n], ids, v,
                      os.path.join(outdir, f"knockout_{v}.png"))
    plot_impact(ids, [impactos.get(v, 0.0) for v in ids],
                os.path.join(outdir, "knockout_impacto.png"),
                f"Impacto relativo do nocaute — {comp.model['name']}")
    print("\nImpacto do nocaute (0 = nenhum efeito):")
    for v in sorted(impactos, key=impactos.get, reverse=True):
        print(f"   {v:>4s} : {impactos[v]:8.3f}")
    return impactos


# --------------------------------------------------------------------------
# 9. Ciclos de realimentacao (assinados)
# --------------------------------------------------------------------------
def signed_arcs(model, include_modulators=True):
    ids = [v["id"] for v in model["variables"]]
    idx = {v: i for i, v in enumerate(ids)}
    arcs = []
    for e in model["edges"]:
        s = TYPE_SIGN[e["type"]]
        arcs.append((idx[e["from"]], idx[e["to"]], s, e["type"]))
        if include_modulators:
            for x in e.get("pos", []):
                arcs.append((idx[x], idx[e["to"]], s, "mod+"))
            for x in e.get("neg", []):
                arcs.append((idx[x], idx[e["to"]], -s, "mod-"))
    return ids, arcs


def find_cycles(model, max_len=5, include_modulators=True):
    ids, arcs = signed_arcs(model, include_modulators)
    n = len(ids)
    adj = [[] for _ in range(n)]
    for i, j, s, t in arcs:
        adj[i].append((j, s, t))
    out = []

    def dfs(start, node, path, sign, visited):
        for nxt, s, t in adj[node]:
            if nxt == start:
                out.append((tuple(path), sign * s))
            elif (nxt > start) and (nxt not in visited) and len(path) < max_len:
                visited.add(nxt)
                path.append(nxt)
                dfs(start, nxt, path, sign * s, visited)
                path.pop()
                visited.remove(nxt)

    for s0 in range(n):
        dfs(s0, s0, [s0], 1, {s0})
    # dedupe
    seen, uniq = set(), []
    for p, s in out:
        key = (p, s)
        if key not in seen:
            seen.add(key)
            uniq.append((p, s))
    return ids, uniq


def print_cycles(model):
    ids, cyc = find_cycles(model)
    print(f"\n=== Ciclos de realimentacao — {model['name']} ===")
    if not cyc:
        print("  (nenhum ciclo)")
    for p, s in sorted(cyc, key=lambda x: (len(x[0]), x[0])):
        nome = " -> ".join(ids[i] for i in p) + " -> " + ids[p[0]]
        tipo = "POSITIVO (+)" if s > 0 else "negativo (-)"
        print(f"  [{tipo}] {nome}")
    return cyc


# --------------------------------------------------------------------------
# 10. DESAFIO 1 — metrica de centralidade para redes biologicas assinadas
# --------------------------------------------------------------------------
MOD_WEIGHT = 1.0     # peso das arestas de modulacao (Pos/Neg)


def signed_weight_matrix(model, include_modulators=True):
    """W[i,j] = efeito (com sinal) de i sobre j. Moduladores viram arcos."""
    ids = [v["id"] for v in model["variables"]]
    idx = {v: i for i, v in enumerate(ids)}
    n = len(ids)
    pv = {k: float(v) for k, v in model.get("parameters", {}).items()}

    def rv(r):
        return float(r) if isinstance(r, (int, float)) else pv[r]

    W = np.zeros((n, n))
    for e in model["edges"]:
        r = rv(e["rate"])
        i, j = idx[e["from"]], idx[e["to"]]
        s = TYPE_SIGN[e["type"]]
        W[i, j] += s * r
        if include_modulators:
            for x in e.get("pos", []):
                W[idx[x], j] += s * r * MOD_WEIGHT
            for x in e.get("neg", []):
                W[idx[x], j] -= s * r * MOD_WEIGHT
    return ids, W


def katz_series(W, alpha, kmax=12):
    """S = sum_{k=1..kmax} alpha^k W^k   (influencia de i sobre j)."""
    n = W.shape[0]
    P = np.eye(n)
    S = np.zeros((n, n))
    for k in range(1, kmax + 1):
        P = P @ W
        S += (alpha ** k) * P
    return S


def centrality(model, factor=0.85, kmax=12, verbose=True):
    """
    Metrica proposta: INFLUENCIA DE SINAL (IS).

      W = A_positivo - A_negativo   (matriz de adjacencia assinada e ponderada)
      S = sum_{k>=1} alpha^k W^k    (Katz assinado, alpha = factor/rho(|W|))

      IS(v)   = sum_j |S[v,j]|        -> magnitude da influencia que v exerce
      pol(v)  = (P - N)/(P + N)       -> polaridade (ativador liquido x supressor)
      REC(v)  = sum_i |S[i,v]|        -> quanto v e influenciado (vulnerabilidade)
    """
    ids, W = signed_weight_matrix(model)
    Wp = np.where(W > 0, W, 0.0)
    Wn = np.where(W < 0, -W, 0.0)

    rho = np.max(np.abs(np.linalg.eigvals(Wp + Wn))) if W.size else 0.0
    alpha = factor / rho if rho > 0 else 0.5

    Sp = katz_series(Wp, alpha, kmax)
    Sn = katz_series(Wn, alpha, kmax)

    ativa = Sp.sum(axis=1)
    inibe = Sn.sum(axis=1)
    infl = ativa + inibe
    receb = (Sp + Sn).sum(axis=0)
    pol = np.where(infl > 0, (ativa - inibe) / np.maximum(infl, 1e-12), 0.0)

    if verbose:
        print(f"\n=== Centralidade (Influencia de Sinal) — {model['name']} ===")
        print(f"    alpha = {alpha:.4f}  (rho = {rho:.4f})\n")
        print(f"    {'no':>4s} {'IS':>10s} {'pol':>8s} {'REC':>10s}")
        for i in np.argsort(infl)[::-1]:
            print(f"    {ids[i]:>4s} {infl[i]:10.4f} {pol[i]:8.3f} {receb[i]:10.4f}")
        topo = ids[int(np.argmax(infl))]
        print(f"\n    no mais influente: {topo}")
    return {"ids": ids, "infl": infl, "pol": pol, "rec": receb, "alpha": alpha}


# --------------------------------------------------------------------------
# 11. Analise estrutural automatica
# --------------------------------------------------------------------------
def structural_report(comp: Compiled):
    print(f"\n--- Analise estrutural: {comp.model['name']} ---")
    ids, cyc = find_cycles(comp.model)
    pos_loops = {}
    for p, s in cyc:
        if s > 0:
            for i in p:
                pos_loops.setdefault(ids[i], []).append(
                    " -> ".join(ids[k] for k in p) + " -> " + ids[p[0]])
    for v in comp.var_ids:
        x = comp.vsym[v]
        f = sp.expand(comp.exprs[v])
        source = sp.simplify(f.subs(x, 0)) != 0          # ha termo independente de x?
        factored = sp.simplify(f / x) if f != 0 else sp.Integer(0)
        autolim = [t for d, t in comp.terms[v] if t.has(x) and sp.simplify(t.subs(x, 0)) == 0]
        print(f"\n  {v}:")
        print(f"    tem fonte independente de {v}? {'SIM' if source else 'NAO'}")
        print(f"    dx/dt divisivel por {v}?      {'SIM' if not source else 'NAO'}")
        print(f"    laco(s) positivo(s) por {v}:  {pos_loops.get(v, ['(nenhum)'])}")
        if not source and factored != 0:
            print(f"    forma fatorada: d{v}/dt = {v} * ( {sp.simplify(factored)} )")
    print()


# --------------------------------------------------------------------------
# 12. CLI
# --------------------------------------------------------------------------
def cmd_all(path, outdir, tfinal, dt):
    os.makedirs(outdir, exist_ok=True)
    model = load_model(path)
    comp = compile_model(model)
    print_equations(comp)
    generate_python(comp, os.path.join(outdir, "modelo_gerado.py"))
    print_cycles(model)
    structural_report(comp)
    t, Y = simulate(comp, tfinal, dt)
    np.savetxt(os.path.join(outdir, "simulacao.csv"),
               np.column_stack([t, Y]), delimiter=",",
               header="t," + ",".join(comp.var_ids), comments="")
    plot_timeseries(t, Y, comp.var_ids, model["name"],
                    os.path.join(outdir, "simulacao.png"))
    knockout_analysis(comp, tfinal, dt, outdir)
    centrality(model)


def main():
    ap = argparse.ArgumentParser(description="Gerador de EDOs a partir de grafos biologicos")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("json")
        p.add_argument("--tf", type=float, default=100.0)
        p.add_argument("--dt", type=float, default=0.02)
        p.add_argument("--out", default="out")

    common(sub.add_parser("eq"))
    p = sub.add_parser("code"); common(p); p.add_argument("-o", "--output", default=None)
    common(sub.add_parser("sim"))
    common(sub.add_parser("knock"))
    common(sub.add_parser("all"))
    common(sub.add_parser("cycles"))
    common(sub.add_parser("cent"))
    p = sub.add_parser("all-dir"); p.add_argument("dir"); p.add_argument("--out", default="out")
    p.add_argument("--tf", type=float, default=100.0); p.add_argument("--dt", type=float, default=0.02)

    a = ap.parse_args()

    if a.cmd == "all-dir":
        for f in sorted(glob.glob(os.path.join(a.dir, "*.json"))):
            name = os.path.splitext(os.path.basename(f))[0]
            print("\n" + "=" * 78)
            print(f"  {name}")
            print("=" * 78)
            cmd_all(f, os.path.join(a.out, name), a.tf, a.dt)
        return

    model = load_model(a.json)
    comp = compile_model(model)

    if a.cmd == "eq":
        print_equations(comp, latex=True)
    elif a.cmd == "code":
        generate_python(comp, a.output or os.path.join(a.out, "modelo_gerado.py"))
    elif a.cmd == "sim":
        os.makedirs(a.out, exist_ok=True)
        t, Y = simulate(comp, a.tf, a.dt)
        np.savetxt(os.path.join(a.out, "simulacao.csv"),
                   np.column_stack([t, Y]), delimiter=",",
                   header="t," + ",".join(comp.var_ids), comments="")
        plot_timeseries(t, Y, comp.var_ids, model["name"],
                        os.path.join(a.out, "simulacao.png"))
    elif a.cmd == "knock":
        knockout_analysis(comp, a.tf, a.dt, a.out)
    elif a.cmd == "cycles":
        print_cycles(model)
        structural_report(comp)
    elif a.cmd == "cent":
        centrality(model)
    elif a.cmd == "all":
        cmd_all(a.json, a.out, a.tf, a.dt)


if __name__ == "__main__":
    main()