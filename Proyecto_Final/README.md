# Proyecto final 8 — Valoración de opciones financieras con Monte Carlo

**Física Computacional (106018C)**, Universidad del Valle, semestre 2026-II
**Autor:** Juan Camilo García Cuartas

Se calcula el precio de una opción de compra (call) europea en el modelo de Black–Scholes de dos formas: con la fórmula cerrada, evaluando la función de distribución normal Φ(x) con la regla de Simpson, y con Monte Carlo, generando números gaussianos con el método de Box–Muller. Se mide cómo decrece el error de Monte Carlo con el número de trayectorias, se resuelve el problema inverso de la volatilidad implícita por bisección y se responde la pregunta central: cuántas trayectorias hacen falta para valorar la opción con un error menor que un centavo, y cómo cambia ese número con la volatilidad.

## Archivos

| Archivo | Qué contiene |
|---|---|
| `modulo_opciones.f90` | Núcleo numérico en Fortran (módulo `opciones`): Box–Muller, Φ(x) con Simpson, Black–Scholes (call y put), Monte Carlo con su error estándar y volatilidad implícita por bisección. Cada subrutina tiene un encabezado con su fórmula, entradas y salidas. |
| `proyecto_opciones_montecarlo.ipynb` | Notebook principal: compila el módulo con F2PY, resuelve las cuatro actividades y la pregunta central, genera las figuras y termina con la celda de verificación PASS/FAIL. |
| `figuras/` | Figuras del informe (`fig1` a `fig7`, en PNG), generadas por el notebook. |
| `informe_proyecto8.pdf` | Informe del proyecto (8 páginas). |
| `informe_proyecto8.tex` | Fuente LaTeX del informe. Se compila con `pdflatex informe_proyecto8.tex` (dos veces) desde esta carpeta, porque usa las figuras de `figuras/`. |
| `README.md` | Este archivo. |

### Subrutinas del módulo `opciones`

| Subrutina | Uso desde Python | Qué hace |
|---|---|---|
| `semilla(s)` | `op.semilla(2026)` | Fija la semilla del generador uniforme de Fortran, para resultados reproducibles. |
| `box_muller(n)` | `z = op.box_muller(n)` | Devuelve n números normales estándar con Box–Muller. |
| `phi(x, m)` | `op.phi(1.0, 200)` | Calcula Φ(x) con Simpson de m subintervalos. |
| `black_scholes(S0, K, r, sigma, T, m)` | `c, p = op.black_scholes(...)` | Precio exacto de la call y la put. |
| `monte_carlo(S0, K, r, sigma, T, n)` | `c, ec, p, ep = op.monte_carlo(...)` | Precio por Monte Carlo con n trayectorias y su error estándar. |
| `vol_implicita(c_obs, S0, K, r, T, m, a, b, tol)` | `sigma, it, info = op.vol_implicita(...)` | Volatilidad implícita por bisección en [a, b]; `info = 1` si el intervalo no encierra la raíz. |

(`op = opc.opciones`, después de `import opc`.)

## Cómo ejecutarlo

**En Google Colab (recomendado):**
1. Abrir `proyecto_opciones_montecarlo.ipynb` en Colab.
2. Ejecutar todas las celdas en orden (*Entorno de ejecución → Ejecutar todas*). El notebook instala `meson` y `ninja`, escribe `modulo_opciones.f90`, lo compila con F2PY y genera las figuras en `figuras/`.
3. Si se modifica el código de Fortran y se recompila, reiniciar el entorno y volver a ejecutar desde el principio: Python no recarga una librería ya importada.

**En un computador local** (requiere `gfortran` y Python con NumPy y Matplotlib):

```bash
pip install meson ninja
python -m numpy.f2py -c modulo_opciones.f90 -m opc   # crea la librería opc
jupyter notebook proyecto_opciones_montecarlo.ipynb  # y ejecutar todas las celdas
```

La ejecución completa tarda menos de un minuto. Las semillas están fijas, así que los números se reproducen exactamente; solo los tiempos de cómputo cambian según el computador.

## Verificación

La última celda del notebook ejecuta los casos de prueba del enunciado y dos pruebas adicionales, e imprime PASS/FAIL:

1. Black–Scholes en el caso base (S0 = K = 100, r = 0.05, σ = 0.2, T = 1): C = 10.4506.
2. Precio por Monte Carlo (10⁶ trayectorias, tres semillas) dentro de tres desviaciones estándar del valor de Black–Scholes.
3. Paridad put–call: C − P = S0 − K e^(−rT), en cuatro casos.
4. Volatilidad implícita: con un precio generado con σ conocida (0.1, 0.2, 0.4) se recupera esa σ.
5. Box–Muller: media 0 y varianza 1 dentro de tres incertidumbres estadísticas.
6. Φ(x) con Simpson frente a la referencia con `math.erf` (solo para comparar).

Resultado esperado: **6 de 6 PASS**.

## Implementación propia

Todo el núcleo numérico está en `modulo_opciones.f90`. De las bibliotecas solo se usa el generador de números uniformes de Fortran (`random_number`), que es la entrada de Box–Muller. NumPy y Matplotlib se usan para tareas auxiliares (arreglos, tablas, ajuste de pendientes y gráficas), y `math.erf` solo como referencia en las comparaciones.

## Referencias

- F. Black y M. Scholes, "The pricing of options and corporate liabilities", *J. Polit. Econ.* 81, 637 (1973).
- P. Glasserman, *Monte Carlo Methods in Financial Engineering*, Springer, 2003, caps. 1–4.
- W. H. Press et al., *Numerical Recipes in Fortran 77*, 2.ª ed., Cambridge University Press, 1992, caps. 6 y 7.
- R. H. Landau, M. J. Páez y C. C. Bordeianu, *Computational Physics: Problem Solving with Python*, 4.ª ed., Wiley-VCH, 2024, secs. 5.3, 5.5 y 6.2.
