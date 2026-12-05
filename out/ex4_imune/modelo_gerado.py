"""
Sistema de EDOs gerado AUTOMATICAMENTE por bio_edos.py.
Modelo: Exemplo 4 — Resposta imune a infecção viral
Nao edite a mao: altere o JSON e regenere.
"""
import numpy as np

MODEL_NAME = 'Exemplo 4 — Resposta imune a infecção viral'
VARIABLES  = ['V', 'I', 'C', 'T']
PARAMETERS = [('beta', 0.5), ('p_V', 0.5), ('c_V', 0.5), ('k_kill', 0.2), ('k_C', 0.3), ('d_C', 0.3), ('k_T', 0.2), ('r_T', 0.1), ('d_T', 0.4)]
INITIAL    = [1.0, 0.1, 0.1, 0.1]


def system(t, y, *params):
    """Retorna dy/dt na ordem de VARIABLES."""
    V = y[0]
    I = y[1]
    C = y[2]
    T = y[3]
    beta = params[0]
    p_V = params[1]
    c_V = params[2]
    k_kill = params[3]
    k_C = params[4]
    d_C = params[5]
    k_T = params[6]
    r_T = params[7]
    d_T = params[8]

    dV = I*p_V - V*c_V
    dI = -I*T*k_kill + V*beta
    dC = -C*d_C + I*k_C
    dT = C*T*r_T + C*k_T - T*d_T

    return np.array([dV, dI, dC, dT], dtype=float)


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
