# Transferência de Hohmann com arrasto atmosférico

Simulação em Python de um satélite transferido de uma órbita circular de 200 km
para outra de 800 km por uma manobra de Hohmann bi-impulsiva, considerando o
arrasto atmosférico.

Código desenvolvido no Trabalho de Conclusão de Curso de Licenciatura em Física
da Universidade Estadual do Sudoeste da Bahia (UESB).

![Trajetórias orbitais](results/figures/trajetorias_orbitais.png)

## O que foi feito

1. Propagação de um período da órbita circular inicial (200 km).
2. Cálculo e aplicação do primeiro impulso.
3. Propagação da órbita elíptica de transferência.
4. Segundo impulso e propagação de um período da órbita final (800 km).
5. Cálculo dos elementos keplerianos e geração dos gráficos.

## Modelo

| Item | Valor |
|---|---|
| Forças | gravidade central (dois corpos) e arrasto atmosférico |
| Atmosfera | Jacchia (1977) |
| Integrador | Runge-Kutta de 4ª ordem, passo de 1 s |
| Massa do satélite | 750 kg |
| Área de referência | 2,5 m² |
| Coeficiente de arrasto | 2,2 |
| Temperatura exosférica | 1000 K no arrasto; 1100 K na densidade gravada |

## Como executar

Requer Python 3.

```bash
pip install -r requirements.txt
python src/main.py
```

Os gráficos abrem em janelas; feche cada uma para continuar.

## Estrutura

```
src/
  main.py             # parâmetros e fases da manobra
  Integracao_Atm.py   # equações do movimento e arrasto
  IMOWEI.py           # modelo atmosférico
  integrador.py       # RK4
  orbita.py           # elementos keplerianos e delta-V
  graficos.py         # figuras
  pastas.py           # pastas de saída
results/
  data/               # arquivos .txt gerados
  figures/            # gráficos .png gerados
```

## Resultados

| Grandeza | Valor |
|---|---|
| Primeiro impulso (ΔVi) | 168,09 m/s |
| Segundo impulso (ΔVf) | 164,46 m/s |
| Tempo de transferência | 0,79 h |

![Altitude e velocidade](results/figures/altura_velocidade.png)

![Elementos keplerianos](results/figures/elementos_keplerianos.png)

## Limitações

- A simulação da manobra não inclui o achatamento da Terra (J2), a pressão de
  radiação solar nem as perturbações do Sol e da Lua.
- Os impulsos são instantâneos.
- A temperatura exosférica é constante.
- A propagação é curta e não representa o decaimento orbital de longo prazo.

## Autor e orientação

- **Autor:** Mateus Alves Brito
- **Orientador:** Prof. Dr. Silvanio Bezerra de Oliveira

## Como citar

BRITO, Mateus Alves. *Modelagem computacional da dinâmica orbital de satélites
artificiais: transferência de Hohmann, elementos keplerianos e perturbações
gravitacionais*. Trabalho de Conclusão de Curso (Licenciatura em Física) –
Universidade Estadual do Sudoeste da Bahia, 2026.

## Referências principais

- CHOBOTOV, V. A. *Orbital mechanics*. Reston: AIAA, 1996.
- KUGA, H. K.; CARRARA, V. *Movimento orbital*. São José dos Campos: INPE, 2011.
