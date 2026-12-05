"""
Sistema de EDOs gerado AUTOMATICAMENTE por bio_edos.py.
Modelo: Exemplo 3 — Nicho célula-tronco
Nao edite a mao: altere o JSON e regenere.
"""
import numpy as np

MODEL_NAME = 'Exemplo 3 — Nicho célula-tronco'
VARIABLES  = ['S', 'P', 'R']
PARAMETERS = [('r_S', 0.3), ('k_diff', 0.1), ('k_inh', 0.15), ('r_R', 0.3), ('d_P', 0.4)]
INITIAL    = [1.0, 1.0, 1.0]


def system(t, y, *params):
    """Retorna dy/dt na ordem de VARIABLES."""
    S = y[0]
    P = y[1]
    R = y[2]
    r_S = params[0]
    k_diff = params[1]
    k_inh = params[2]
    r_R = params[3]
    d_P = params[4]

    dS = S*(-R*k_diff + r_S)
    dP = -P*d_P + R*S*k_diff
    dR = R*(-P*k_inh + r_R)

    return np.array([dS, dP, dR], dtype=float)


def ode_system(t, u, constants):
    """Assinatura compativel com codigo_runge_kutta4.py."""
    return system(t, u, *constants)


if __name__ == "__main__":
    from scipy.integrate import solve_ivp
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    p = [v for _, v in PARAMETERS]
    t_end = 100.0
    sol = solve_ivp(lambda tt, yy: system(tt, yy, *p), (0, t_end),
                    np.array(INITIAL, float),
                    t_eval=np.linspace(0, t_end, 2001), method='LSODA')
    for i, name in enumerate(VARIABLES):
        plt.plot(sol.t, sol.y[i], label=name)
    plt.xlabel('tempo'); plt.ylabel('populacao')
    plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig('simulacao.png', dpi=140)
    print('Figura salva em simulacao.png')
