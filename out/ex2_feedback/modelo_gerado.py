"""
Sistema de EDOs gerado AUTOMATICAMENTE por bio_edos.py.
Modelo: Exemplo 2 — Feedback positivo com controle inibitório
Nao edite a mao: altere o JSON e regenere.
"""
import numpy as np

MODEL_NAME = 'Exemplo 2 — Feedback positivo com controle inibitório'
VARIABLES  = ['A', 'B']
PARAMETERS = [('r_A', 0.4), ('k1', 0.5), ('k2', 0.2), ('d_B', 0.3)]
INITIAL    = [2.0, 1.0]


def system(t, y, *params):
    """Retorna dy/dt na ordem de VARIABLES."""
    A = y[0]
    B = y[1]
    r_A = params[0]
    k1 = params[1]
    k2 = params[2]
    d_B = params[3]

    dA = A*(-B*k2 + r_A)
    dB = A*k1 - B*d_B

    return np.array([dA, dB], dtype=float)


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
