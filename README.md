# Simulador-de-Particulas-Movimiento-Browniano-sin-potenciales-de-maxwell-
Simulador 3D de Difusión y Presión Osmótica en Python (PySide6, PyQtGraph y NumPy) que modela el comportamiento de partículas en dos regiones esféricas concéntricas con relación 7:1  separadas por una membrana permeable. Permite configurar condiciones iniciales, y observar en tiempo real magnitudes termodinámicas y de difusión. En caso de necesitar marco teórico y bibliografia consultar:

<https://jude9908.github.io/Simulador-de-Particulas-Movimiento-Browniano-sin-potenciales-de-maxwell-/>

Trae consigo los read.me del simulador. esta disponible tanto para Linux como Windows fue desarrollado como proyecto de Mecanica Estadistica Universidad Francisco Jose de Caldas. (2026). Simulador de movimiento browniano (V1.3) [Software]. de uso libre para el desarrollo de actividades academicas, informativas o experimentales, con sus respetivos derechos de autor y bibliografía.

```[cite: 2, 6, 7]
Simulador_V1.3/
├── README.md
├── scripts/
│   ├── install.sh          # Script de instalación de dependencias
│   ├── diagnose.sh         # Script de diagnóstico del entorno
│   ├── run.sh              # Lanzador principal de la simulación
│   ├── create_launcher.sh  # Generador de acceso directo de escritorio
│   └── remove_launcher.sh  # Eliminador del acceso directo
└── src/
    └── simulator/
        ├── __main__.py      # Punto de entrada ejecutable
        ├── controller.py    # Controlador de la simulación y temporizadores
        ├── export.py        # Exportador a CSV y PNG
        ├── core/            # Motor físico, geometría, colisiones y estado
        └── ui/              # Interfaz gráfica PySide6 (ventanas, controles, gráficas)"
```
## Requisitos del Sistema y Dependencias

Para ejecutar el **Simulador de Partículas, asegúrate de contar con los siguientes requisitos:
1. Requisitos de Software
- **Python:** Versión 3.9 o superior.
- **Sistema Operativo:** Linux (probado en Fedora / Ubuntu), Windows 10/11 o macOS.

2. Dependencias de Python (`requirements.txt`)
Las librerías principales del proyecto son:

- `PySide6>=6.5.0` (Interfaz gráfica de usuario basada en Qt6)
- `numpy>=1.24.0` (Cálculos numéricos y vectores de partículas)
- `pyqtgraph>=0.13.0` (Renderizado acelerado de gráficas estadísticas)
- `PyOpenGL>=3.1.6` (Renderizado 3D de esferas y trayectorias)

3. Para entorno Virtual 
- Crear el entorno virtual: `python3 -m venv venv`
- Activar en Linux / macOS: `source venv/bin/activate`
- Activar en Windows: `venv\Scripts\activate`

4. Instalación y Ejecución
- Instalar dependencias desde la raíz del proyecto: `pip install -r requirements.txt`
- Ejecutar la aplicación: `python main.py` (o el punto de entrada correspondiente de tu paquete `simulator`)

---

Instalación Rápida

1. **Clonar el repositorio:**
   ```bash
   git clone [https://github.com/jude9908/Simulador-de-Particulas-Movimiento-Browniano-sin-potenciales-de-maxwell-.git](https://github.com/jude9908/Simulador-de-Particulas-Movimiento-Browniano-sin-potenciales-de-maxwell-.git)
   cd Simulador-de-Particulas-Movimiento-Browniano-sin-potenciales-de-maxwell-

```[cite: 2, 6, 7]
DEFINICIONES:
Magnitud / Concepto                    Formula usada                                                   Notas / Definicion
---------------------------------------------------------------------------------------------------------------------------------------------------
Probabilidad interior / exterior     p_int = V_int / V_T ,   p_ext = V_ext / V_T = 1 - p_int           Relacion volumetrica 1:7 -> p_int = 1/8, p_ext = 7/8
Radios esfericos equivalentes         R_int = (3 V_int / (4 pi))^(1/3) ,   R_ext = (3 V_T / (4 pi))^(1/3)
Ocupacion esperada en equilibrio     N*_eq = N p_int ,   N_c,eq = N p_ext
Desviacion / error de ocupacion      error_N = N* - N p_int ,   desviacion = N* - round(N p_int)
Desviacion tipica binomial           sigma = sqrt(N p_int p_ext)
Criterio de equilibrio aproximado    |N* - N p_int| <= max(1 , k sigma)
Energia cinetica total               K_T = (1/2) m sum_i |v_i|^2
Temperatura efectiva global          T = 2 K_T / (3 N k_B)
Rapidez cuadratica media             v_rms = sqrt(2 K_T / (N m))
Coeficiente de difusion              D = k_B T / (m gamma)
Escala caracteristica de difusion     tau_dif = R_int^2 / D = m gamma R_int^2 / (k_B T) ,   f_dif = 1 / tau_dif
Tasas teoricas por particula         k_(ext->int) = p_int / tau_dif ,   k_(int->ext) = p_ext / tau_dif
Presiones locales                    P0 = N* k_B T / V_int ,   Pc = N_c k_B T / V_ext
Presion global reportada (P_total)   P_total = 2 K_T / (3 V_T)                                         Suma global pedida; distinta de N k_B T / V_T
Diferencia de presiones              Delta P = P0 - Pc ,   |Delta P| = |P0 - Pc|
Entropia configuracional             S_conf = k_B [ N* ln(V_int / (N* V_p)) + N_c ln(V_ext / (N_c V_p)) ]
Cambio de entropia                   Delta S = S_conf(t) - S_conf(t_prev) ,   |Delta S| = |Delta S|
Probabilidad del macroestado         P(N*, N_c | N) = C(N, N*) p_int^(N*) p_ext^(N_c)
Tasas / frecuencias medidas          k_med(ext->int) = cruces_in / int(N_c dt) ,   f_med = (cruces_in + cruces_out) / t_med
```[cite: 6, 7]

Parametros utilizados:                                   Simbolo        Valor / Configuracion                 Unidad / Nota
---------------------------------------------------------------------------------------------------------------------------------------------------
Constante de Boltzmann                       k_B            1.38e-23                              J/K
Masa de particula                            m              6.5e-20                               kg
Volumen interior                             V_int / V*     4.2e-18                               m^3 (R_int aprox. 1.001 um)
Volumen exterior                             V_ext / V_c    29.4e-18                              m^3 (cascaron concentrico)
Volumen total                                V_T            33.6e-18                              m^3 (R_ext aprox. 2.002 um)
Relacion volumetrica                         V_int : V_ext  1 : 7                                 p_int = 1/8 = 0.125, p_ext = 7/8 = 0.875
Radio fisico de particula                    r_p            2.5e-8                                m
Volumen fisico de particula                  V_p            6.5e-23                               m^3 (usado en S_conf)
Rapidez inicial uniforme                     v_0            [0.20, 0.60]                          m/s
Coeficiente de amortiguamiento / friccion    gamma          1e5, 1e6 (por defecto), 1e7          s^-1 (seleccion manual)
Escala de reloj nominal                      dt_nom         1e7                                   s nominales por s real activo
Maximo de particulas                         N_max          10000                                 particulas
Particulas en corridas experimentales        N              5000                                  N*_eq = 625, N_c,eq = 4375, sigma aprox. 23.38
Banda de equilibrio estadistico              +-2 sigma      N* en [578, 672]                      para N = 5000 (|N* - N p_int| <= max(1, k*sigma))
Intervalos de observacion en corridas        dt_cin         0, 10, 20, 30                         min cinematicos
