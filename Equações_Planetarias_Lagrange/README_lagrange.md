# Equações planetárias de Lagrange: perturbação do geopotencial

A Terra não é uma esfera homogênea, e essa não uniformidade altera a órbita de
um satélite ao longo do tempo. Este programa calcula essa evolução durante
180 dias com as equações planetárias de Lagrange, considerando os coeficientes
zonais J2, J3 e J4, para inclinações de 30°, 45° e 60°.

![Nodo ascendente e excentricidade](results/figures/lagrange.png)

## Elementos orbitais

| Símbolo | Elemento |
|---|---|
| $a$ | semieixo maior |
| $e$ | excentricidade |
| $i$ | inclinação |
| $\Omega$ | ascensão reta do nodo ascendente |
| $\omega$ | argumento do perigeu |
| $M$ | anomalia média |

## Função perturbadora

A função perturbadora é a soma $R = R_{J2} + R_{J3} + R_{J4}$, com
$n = \sqrt{\mu/a^3}$:

$$R_{J2} = -\frac{1}{4} J_2 R_T^2 n^2 (1-e^2)^{-3/2} (3\sin^2 i - 2)$$

$$R_{J3} = -\frac{3}{8} J_3 R_T^3 \frac{n^2 e \sin i}{a (1-e^2)^{5/2}} (5\sin^2 i - 4) \sin\omega$$

$$R_{J4} = -\frac{3}{128} J_4 R_T^4 \frac{n^2}{a^2 (1-e^2)^{7/2}} \left[10 e^2 \sin^2 i (7\sin^2 i - 6)\cos 2\omega - (3e^2+2)(35\sin^4 i - 40\sin^2 i + 8)\right]$$

A expressão não depende de $\Omega$ nem de $M$, portanto
$\partial R/\partial\Omega = \partial R/\partial M = 0$ e o semieixo maior
permanece constante.

## Equações de Lagrange

$$\frac{da}{dt} = \frac{2}{na}\frac{\partial R}{\partial M} = 0$$

$$\frac{de}{dt} = -\frac{\sqrt{1-e^2}}{na^2 e}\frac{\partial R}{\partial \omega}$$

$$\frac{di}{dt} = \frac{\cos i}{na^2\sqrt{1-e^2}\sin i}\frac{\partial R}{\partial \omega}$$

$$\frac{d\Omega}{dt} = \frac{1}{na^2\sqrt{1-e^2}\sin i}\frac{\partial R}{\partial i}$$

$$\frac{d\omega}{dt} = \frac{\sqrt{1-e^2}}{na^2 e}\frac{\partial R}{\partial e} - \frac{\cos i}{na^2\sqrt{1-e^2}\sin i}\frac{\partial R}{\partial i}$$

$$\frac{dM}{dt} = n - \frac{2}{na}\frac{\partial R}{\partial a} - \frac{1-e^2}{na^2 e}\frac{\partial R}{\partial e}$$

## Método numérico

- As derivadas parciais de $R$ são calculadas por diferenças finitas centradas.
- O sistema é integrado com `scipy.integrate.odeint`.
- Os resultados são registrados a cada 0,01 dia.

## Constantes e condições iniciais

| Constante | Valor |
|---|---|
| Raio da Terra $R_T$ | 6378,14 km |
| $\mu$ | 3,98 × 10⁵ km³/s² |
| J2 | 1,082 × 10⁻³ |
| J3 | −2,5 × 10⁻⁶ |
| J4 | −1,6 × 10⁻⁶ |

| Condição inicial | Valor |
|---|---|
| $a_0$ | 7000 km |
| $e_0$ | 0,01 |
| $i_0$ | 30°, 45° e 60° |
| $\Omega_0$ | 60° |
| $\omega_0$ | 45° |
| $M_0$ | 60° |

## Resultados

| Inclinação | Ω após 180 dias (acumulado) | Taxa média |
|---|---|---|
| 30° | −1058° | −6,2°/dia |
| 45° | −854° | −5,1°/dia |
| 60° | −587° | −3,6°/dia |

- **Nodo ascendente:** regride continuamente, mais rápido nas inclinações
  menores, pois a taxa devida ao J2 é proporcional a $\cos i$. O ângulo é
  acumulado, sem redução ao intervalo de 0° a 360°.
- **Excentricidade:** oscila entre aproximadamente 0,0087 e 0,0103.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `src/main.py` | condições iniciais, integração e gravação dos dados |
| `src/constantes.py` | constantes do modelo |
| `src/perturbacao.py` | função perturbadora |
| `src/equacoes.py` | equações de Lagrange |
| `src/graficos.py` | figura |
| `src/pastas.py` | pastas de saída |

## Como executar

Na pasta `lagrange-j2`:

```bash
pip install -r ../requirements.txt
python src/main.py
```

Saídas:

- `results/data/lagrange_i30.txt`, `lagrange_i45.txt` e `lagrange_i60.txt`,
  com tempo (dias), Ω (graus) e excentricidade;
- `results/figures/lagrange.png`.

## Limitações

- Considera apenas o geopotencial zonal; não inclui arrasto, radiação solar nem
  a atração do Sol e da Lua.
- A função perturbadora não tem os termos que dependem da anomalia média.
- As equações têm singularidades para $e = 0$ ou $i = 0$.
