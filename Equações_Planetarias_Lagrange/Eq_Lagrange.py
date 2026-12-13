import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt

# ==========================================
# 1. Constantes do Modelo
# ==========================================
RM = 6378.14
J2 = 1.082e-3
J3 = -2.5e-6
J4 = -1.6e-6
MU = 3.98e5

# ==========================================
# 2. Função Perturbadora
# ==========================================
def R_geopotencial(a, e, i, omega, M):

    n = np.sqrt(MU / a**3)
    R_total = 0.0

    # J2
    R_total += -0.25 * RM**2 * J2 * n**2 * (1 - e**2)**(-1.5) * (-2 + 3*np.sin(i)**2)

    # J3
    R_total += -0.375 * RM**3 * J3 * n**2 * np.sin(i) * e / (a*(1-e**2)**2.5) * \
               (-4 + 5*np.sin(i)**2) * np.sin(omega)

    # J4
    R_total += -(3/128) * RM**4 * J4 * n**2 / (a**2*(1-e**2)**3.5) * \
               (10*e**2*np.sin(i)**2*(7*np.sin(i)**2 - 6)*np.cos(2*omega)
               - (3*e**2 + 2)*(35*np.sin(i)**4 - 40*np.sin(i)**2 + 8))

    return R_total


# ==========================================
# 3. Equações de Lagrange
# ==========================================
def equacoes_lagrange(estado, t):

    a, e, i, Omega, omega, M = estado
    n = np.sqrt(MU / a**3)

    eps_a = 1e-3
    eps_e = 1e-8
    eps_ang = 1e-6

    dR_da = (R_geopotencial(a+eps_a,e,i,omega,M) - R_geopotencial(a-eps_a,e,i,omega,M))/(2*eps_a)
    dR_de = (R_geopotencial(a,e+eps_e,i,omega,M) - R_geopotencial(a,e-eps_e,i,omega,M))/(2*eps_e)
    dR_di = (R_geopotencial(a,e,i+eps_ang,omega,M) - R_geopotencial(a,e,i-eps_ang,omega,M))/(2*eps_ang)
    dR_domega = (R_geopotencial(a,e,i,omega+eps_ang,M) - R_geopotencial(a,e,i,omega-eps_ang,M))/(2*eps_ang)

    dR_dOmega = 0.0
    dR_dM = 0.0

    e_safe = max(e,1e-10)
    sin_i = max(np.sin(i),1e-10)
    raiz = np.sqrt(1-e**2)

    da_dt = (2/(n*a))*dR_dM
    de_dt = -(raiz/(n*a**2*e_safe))*dR_domega
    di_dt = (np.cos(i)/(n*a**2*raiz*sin_i))*dR_domega
    dOmega_dt = (1/(n*a**2*raiz*sin_i))*dR_di
    domega_dt = (raiz/(n*a**2*e_safe))*dR_de - (np.cos(i)/(n*a**2*raiz*sin_i))*dR_di
    dM_dt = n - (2/(n*a))*dR_da - ((1-e**2)/(n*a**2*e_safe))*dR_de

    return [da_dt,de_dt,di_dt,dOmega_dt,domega_dt,dM_dt]


# ==========================================
# 4. Tempo
# ==========================================
tempos_dias = np.arange(0,180,0.01)
tempos_seg = tempos_dias * 24 * 3600

# ==========================================
# 5. Condições Iniciais
# ==========================================
a0 = 6900
e0 = 0.01
Omega0 = np.radians(60)
omega0 = np.radians(45)
M0 = np.radians(60)

# ==========================================
# 6. Resolver para i = 30,45,60
# ==========================================
def resolver(inclinacao):

    estado0 = [
        a0,
        e0,
        np.radians(inclinacao),
        Omega0,
        omega0,
        M0
    ]

    sol = odeint(equacoes_lagrange, estado0, tempos_seg)

    Omega = np.degrees(sol[:,3])
    e = sol[:,1]

    return Omega, e


Omega_30, e_30 = resolver(30)
Omega_45, e_45 = resolver(45)
Omega_60, e_60 = resolver(60)

# ==========================================
# 7. GRÁFICOS
# ==========================================
plt.figure(figsize=(12,5))

# ---------------------------------
# Nodo Ascendente
# ---------------------------------
plt.subplot(1,2,1)

plt.plot(tempos_dias, Omega_30, label="i = 30°", linewidth=2)
plt.plot(tempos_dias, Omega_45, label="i = 45°", linewidth=2)
plt.plot(tempos_dias, Omega_60, label="i = 60°", linewidth=2)

plt.title(rf"Variação Secular de $\Omega$ (a={a0} km)")
plt.xlabel("Tempo (Dias)")
plt.ylabel(r"$\Omega$ (graus)")
plt.grid(True)
plt.legend()

# ---------------------------------
# Excentricidade
# ---------------------------------
plt.subplot(1,2,2)

plt.plot(tempos_dias, e_30, label="i = 30°", linewidth=2)
plt.plot(tempos_dias, e_45, label="i = 45°", linewidth=2)
plt.plot(tempos_dias, e_60, label="i = 60°", linewidth=2)

plt.title(f"Variação da Excentricidade (a={a0} km)")
plt.xlabel("Tempo (Dias)")
plt.ylabel("e")
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()