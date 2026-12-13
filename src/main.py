import math
import numpy as np
import matplotlib.pyplot as plt
import os
from IMOWEI import IMOWEI
from Integracao_Atm import f_orbital_com_arrasto


# --- FUNÇÕES DE APOIO ---
def elem_kepler(x):
    mi = 3.9860320e14
    pi = 3.14159265358980
    dpi = pi + pi
    deg = 180.0 / pi
    
    xx, y, z, xp, yp, zp = x
    r = math.sqrt(xx**2 + y**2 + z**2)
    v = math.sqrt(xp**2 + yp**2 + zp**2)
    
    a = abs(r * mi / (2.0 * mi - r * (v**2)))
    rrp = xx*xp + y*yp + z*zp
    nm = math.sqrt(mi / (a**3))
    e = math.sqrt((rrp / (nm * (a**2)))**2 + ((a - r) / a)**2)
    
    hx = y*zp - z*yp
    hy = z*xp - xx*zp
    hz = xx*yp - y*xp
    h = math.sqrt(hx**2 + hy**2 + hz**2)
    
    if h < 1e-10: 
        return None
    
    In = math.atan2(math.sqrt(hx*hx + hy*hy), hz)
    omega = math.atan2(hx, -hy) % dpi
    
    esenu = (rrp / mi) * math.sqrt(mi / a)
    ecosu = 1.0 - r / a
    u = math.atan2(esenu, ecosu) % dpi
    m = (u - esenu) % dpi
    
    senlv = (y * math.cos(omega) - xx * math.sin(omega)) / (r * math.cos(In))
    coslv = (xx * math.cos(omega) + y * math.sin(omega)) / r
    lv = math.atan2(senlv, coslv)
    
    farg = max(min(((a * (1.0 - e**2) / r) - 1.0) / e, 1.0), -1.0)
    f = math.acos(farg)
    if rrp <= 0.0: 
        f = dpi - f
    
    w = (lv - f) % dpi
    return a, e, In*deg, omega*deg, w*deg, m*deg, u*deg


def rk4(n, t, dt, x, f_func, area, massa, cd):
    k1 = f_func(t, n, x, area, massa, cd)
    wk2 = [x[i] + dt * k1[i] / 2 for i in range(n)]
    k2 = f_func(t, n, wk2, area, massa, cd)
    wk3 = [x[i] + dt * k2[i] / 2 for i in range(n)]
    k3 = f_func(t, n, wk3, area, massa, cd)
    wk4 = [x[i] + dt * k3[i] for i in range(n)]
    k4 = f_func(t, n, wk4, area, massa, cd)
    
    return [x[i] + dt * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6 for i in range(n)]


def deltas(ri, rf):
    mi = 3.9860320e14
    dvi = math.sqrt(mi * (2.0/ri - 2.0/(ri + rf))) - math.sqrt(mi/ri)
    dvf = math.sqrt(mi/rf) - math.sqrt(mi * (2.0/rf - 2.0/(ri + rf)))
    ptrans = math.pi * math.sqrt(((rf + ri) / 2)**3 / mi)
    return dvi, dvf, ptrans


def plot_trajetorias():
    """Plota as trajetórias orbitais"""
    try:
        # Carregar dados
        orb_in = np.loadtxt('OIN.dat')
        orb_tr = np.loadtxt('OTR.dat')
        orb_fi = np.loadtxt('OFI.dat')
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
        
        # Plot 2D (XY)
        ax1.plot(orb_in[:,0]/1000, orb_in[:,1]/1000, 'b-', label='Órbita Inicial (200 km)', linewidth=2)
        ax1.plot(orb_tr[:,0]/1000, orb_tr[:,1]/1000, 'r--', label='Transferência', linewidth=1.5)
        ax1.plot(orb_fi[:,0]/1000, orb_fi[:,1]/1000, 'g-', label='Órbita Final (800 km)', linewidth=2)
        ax1.plot(0, 0, 'yo', markersize=10, label='Terra')
        ax1.set_xlabel('X (km)')
        ax1.set_ylabel('Y (km)')
        ax1.set_title('Trajetórias Orbitais - Plano XY')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        ax1.axis('equal')
        
        # Plot 3D
        from mpl_toolkits.mplot3d import Axes3D
        ax2 = fig.add_subplot(122, projection='3d')
        ax2.plot(orb_in[:,0]/1000, orb_in[:,1]/1000, orb_in[:,2]/1000, 'b-', alpha=0.7, label='Inicial')
        ax2.plot(orb_tr[:,0]/1000, orb_tr[:,1]/1000, orb_tr[:,2]/1000, 'r-', alpha=0.7, label='Transferência')
        ax2.plot(orb_fi[:,0]/1000, orb_fi[:,1]/1000, orb_fi[:,2]/1000, 'g-', alpha=0.7, label='Final')
        ax2.set_xlabel('X (km)')
        ax2.set_ylabel('Y (km)')
        ax2.set_zlabel('Z (km)')
        ax2.set_title('Trajetórias Orbitais - 3D')
        ax2.legend()
        
        plt.tight_layout()
        plt.savefig('trajetorias_orbitais.png', dpi=300, bbox_inches='tight')
        plt.show()
        
    except Exception as e:
        print(f"Erro ao plotar trajetórias: {e}")

def plot_altura_velocidade():
    """Plota altura e velocidade ao longo do tempo"""
    try:
        # Carregar dados
        alt_in = np.loadtxt('OIN_AL.dat')
        alt_tr = np.loadtxt('OTR_AL.dat')
        alt_fi = np.loadtxt('OFI_AL.dat')
        
        vel_in = np.loadtxt('OIN_VE.dat')
        vel_tr = np.loadtxt('OTR_VE.dat')
        vel_fi = np.loadtxt('OFI_VE.dat')
        
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
        
        # Plot altitude
        ax1.plot(alt_in[:,0]/3600, alt_in[:,1], 'b-', label='Órbita Inicial')
        ax1.plot(alt_tr[:,0]/3600, alt_tr[:,1], 'r-', label='Transferência')
        ax1.plot(alt_fi[:,0]/3600, alt_fi[:,1], 'g-', label='Órbita Final')
        ax1.set_xlabel('Tempo (horas)')
        ax1.set_ylabel('Altitude (km)')
        ax1.set_title('Evolução da Altitude')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        
        # Plot velocidade
        ax2.plot(vel_in[:,0]/3600, vel_in[:,1], 'b-', label='Órbita Inicial')
        ax2.plot(vel_tr[:,0]/3600, vel_tr[:,1], 'r-', label='Transferência')
        ax2.plot(vel_fi[:,0]/3600, vel_fi[:,1], 'g-', label='Órbita Final')
        ax2.set_xlabel('Tempo (horas)')
        ax2.set_ylabel('Velocidade (km/s)')
        ax2.set_title('Evolução da Velocidade')
        ax2.legend()
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig('altura_velocidade.png', dpi=300, bbox_inches='tight')
        plt.show()
        
    except Exception as e:
        print(f"Erro ao plotar altura/velocidade: {e}")

def plot_elementos_keplerianos():
    """Plota a evolução dos elementos keplerianos"""
    try:
        kin = np.loadtxt('K_IN.dat')
        ktr = np.loadtxt('K_TR.dat')
        kfi = np.loadtxt('K_FI.dat')
        
        fig, axes = plt.subplots(2, 3, figsize=(18, 10))
        axes = axes.flatten()
        
        elementos_nomes = [
            'Semi-eixo maior (km)', 
            'Excentricidade', 
            'Inclinação (graus)', 
            'Long. Nodo Asc. (graus)', 
            'Argumento Perigeu (graus)', 
            'Anomalia Média (graus)'
        ]
        
        for i in range(6):
            axes[i].plot(kin[:,0]/3600, kin[:,i+1], 'b-', label='Inicial', alpha=0.7)
            axes[i].plot(ktr[:,0]/3600, ktr[:,i+1], 'r-', label='Transferência', alpha=0.7)
            axes[i].plot(kfi[:,0]/3600, kfi[:,i+1], 'g-', label='Final', alpha=0.7)
            axes[i].set_xlabel('Tempo (horas)')
            axes[i].set_ylabel(elementos_nomes[i])
            axes[i].legend()
            axes[i].grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig('elementos_keplerianos.png', dpi=300, bbox_inches='tight')
        plt.show()
        
    except Exception as e:
        print(f"Erro ao plotar elementos keplerianos: {e}")

def plot_resumo_manobra():
    """Plot resumindo a manobra de Hohmann"""
    try:
        with open('DELTAS.dat', 'r') as f:
            lines = f.readlines()
        
        dvi, dvf, ptr = 0, 0, 0
        for line in lines:
            if 'DVI' in line:
                dvi = float(line.split('=')[1].split()[0])
            elif 'DVF' in line:
                dvf = float(line.split('=')[1].split()[0])
            elif 'PTR' in line:
                ptr = float(line.split('=')[1].split()[0])
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        
        # Gráfico de barras dos delta-V
        manobras = ['Impulso Inicial', 'Impulso Final']
        deltas_v = [dvi, dvf]
        cores = ['red', 'blue']
        bars = ax1.bar(manobras, deltas_v, color=cores, alpha=0.7)
        ax1.set_ylabel('Delta-V (m/s)')
        ax1.set_title('Manobras de Hohmann - Delta-V')
        ax1.grid(True, alpha=0.3)
        
        for bar, v in zip(bars, deltas_v):
            ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 5, 
                    f'{v:.1f} m/s', ha='center', va='bottom')
        
        # Gráfico de pizza do tempo
        tempo_transferencia = [ptr, 24-ptr] if ptr < 24 else [ptr, 0]
        labels = ['Transferência', 'Restante do dia']
        ax2.pie(tempo_transferencia, labels=labels, autopct='%1.1f%%', startangle=90)
        ax2.set_title(f'Tempo de Transferência: {ptr:.2f} horas')
        
        plt.tight_layout()
        plt.savefig('resumo_manobra.png', dpi=300, bbox_inches='tight')
        plt.show()
        
    except Exception as e:
        print(f"Erro ao plotar resumo da manobra: {e}")

def gerar_relatorio_completo():
    """Gera todos os gráficos automaticamente"""
    print("\n" + "="*60)
    print("GERANDO RELATÓRIO GRÁFICO COMPLETO")
    print("="*60)
    
    plot_trajetorias() 
    plot_altura_velocidade()
    plot_elementos_keplerianos()
    plot_resumo_manobra()
    
    print("\n✅ Relatório gráfico concluído!")
    print("📊 Gráficos gerados:")
    print("   - trajetorias_orbitais.png")
    print("   - altura_velocidade.png")
    print("   - elementos_keplerianos.png")
    print("   - resumo_manobra.png")



# --- MAIN ---
def main():

    mi = 3.9860320e14
    re = 6378165.0

    dt = 1.0
    t = 0.0

    area_sat = 2.5
    massa_sat = 750.0
    cd_sat = 2.2
    texo = 1100.0

    f_names = [
        'OIN.dat','OIN_AL.dat','OIN_VE.dat','OIN_AT.dat','K_IN.dat',
        'OTR.dat','OTR_AL.dat','OTR_VE.dat','OTR_AT.dat','K_TR.dat',
        'OFI.dat','OFI_AL.dat','OFI_VE.dat','OFI_AT.dat','K_FI.dat','DELTAS.dat'
    ]

    files = {name: open(name,'w') for name in f_names}

    alt_inicial = 200e3

    x = [re + alt_inicial,0.0,0.0,0.0,math.sqrt(mi/(re+alt_inicial)),0.0]

    periodo = 2*math.pi*math.sqrt(x[0]**3/mi)

    print("Simulando Órbita Inicial...")

    for _ in range(int(periodo/dt)):

        t+=dt

        x=rk4(6,t,dt,x,f_orbital_com_arrasto,area_sat,massa_sat,cd_sat)

        pos_m = math.sqrt(x[0]**2+x[1]**2+x[2]**2)

        alt_km=(pos_m-re)/1000
        vel_kms=math.sqrt(x[3]**2+x[4]**2+x[5]**2)/1000

        _,_,rho,_=IMOWEI(texo,alt_km)

        files['OIN.dat'].write(f"{x[0]} {x[1]} {x[2]}\n")
        files['OIN_AL.dat'].write(f"{t} {alt_km}\n")
        files['OIN_VE.dat'].write(f"{t} {vel_kms}\n")
        files['OIN_AT.dat'].write(f"{t} {rho}\n")

        kepl=elem_kepler(x)
        if kepl:
            files['K_IN.dat'].write(f"{t} {' '.join(map(str,kepl))}\n")

    ri = math.sqrt(x[0]**2 + x[1]**2 + x[2]**2)
    rf = re + 800e3

    dvi,dvf,ptrans=deltas(ri,rf)

    files['DELTAS.dat'].write(f"DVI={dvi}\nDVF={dvf}\nPTR={ptrans/3600}")

    # CORREÇÃO vetor unitário velocidade
    vel = math.sqrt(x[3]**2 + x[4]**2 + x[5]**2)
    v_unit = [x[3]/vel, x[4]/vel, x[5]/vel]

    x[3:6] = [x[i+3] + dvi*v_unit[i] for i in range(3)]

    print("Simulando Transferência...")

    for _ in range(int(ptrans/dt)):

        t+=dt
        x=rk4(6,t,dt,x,f_orbital_com_arrasto,area_sat,massa_sat,cd_sat)

        pos_m = math.sqrt(x[0]**2+x[1]**2+x[2]**2)
        alt_km=(pos_m-re)/1000
        vel_kms=math.sqrt(x[3]**2+x[4]**2+x[5]**2)/1000

        _,_,rho,_=IMOWEI(texo,alt_km)

        files['OTR.dat'].write(f"{x[0]} {x[1]} {x[2]}\n")
        files['OTR_AL.dat'].write(f"{t} {alt_km}\n")
        files['OTR_VE.dat'].write(f"{t} {vel_kms}\n")
        files['OTR_AT.dat'].write(f"{t} {rho}\n")

        kepl=elem_kepler(x)
        if kepl:
            files['K_TR.dat'].write(f"{t} {' '.join(map(str,kepl))}\n")

    vel_atual = math.sqrt(x[3]**2+x[4]**2+x[5]**2)
    v_unit=[x[3]/vel_atual,x[4]/vel_atual,x[5]/vel_atual]

    x[3:6]=[x[i+3]+dvf*v_unit[i] for i in range(3)]

    print("Simulando Órbita Final...")

    periodo_f = 2*math.pi*math.sqrt(rf**3/mi)

    for _ in range(int(periodo_f/dt)):

        t+=dt
        x=rk4(6,t,dt,x,f_orbital_com_arrasto,area_sat,massa_sat,cd_sat)

        pos_m = math.sqrt(x[0]**2+x[1]**2+x[2]**2)
        alt_km=(pos_m-re)/1000
        vel_kms=math.sqrt(x[3]**2+x[4]**2+x[5]**2)/1000

        _,_,rho,_=IMOWEI(texo,alt_km)

        files['OFI.dat'].write(f"{x[0]} {x[1]} {x[2]}\n")
        files['OFI_AL.dat'].write(f"{t} {alt_km}\n")
        files['OFI_VE.dat'].write(f"{t} {vel_kms}\n")
        files['OFI_AT.dat'].write(f"{t} {rho}\n")

        kepl=elem_kepler(x)
        if kepl:
            files['K_FI.dat'].write(f"{t} {' '.join(map(str,kepl))}\n")

    for f in files.values():
        f.close()

    print("Simulação concluída!")
    gerar_relatorio_completo() 
    

if __name__=="__main__":
    main()