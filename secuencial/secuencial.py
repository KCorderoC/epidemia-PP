# simulación secuencial

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import time
import csv
import os

# los parametros
FILAS          = 100
COLUMNAS       = 100
DIAS           = 365

PROB_CONTAGIO  = 0.30
PROB_RECUPERAR = 0.10
PROB_MUERTE    = 0.005

SUSCEPTIBLE = 0
INFECTADO   = 1
RECUPERADO  = 2
MUERTO      = 3

R0 = PROB_CONTAGIO / PROB_RECUPERAR  # = 3.0

# la grilla inicial

def crear_grilla(filas, columnas, seed=42):
    rng = np.random.default_rng(seed)  # generador local, NO global, np.random con seed siempre igual
    grilla = np.zeros((filas, columnas), dtype=np.int8)
    centro_f = filas // 2
    centro_c = columnas // 2
    for _ in range(5):
        f = centro_f + int(rng.integers(-2, 3))
        c = centro_c + int(rng.integers(-2, 3))
        grilla[f, c] = INFECTADO
    return grilla

# actualizar un dia, dados generados con semilla (seed + dia*10000) → determinista

def actualizar_dia(grilla, dia, seed_base=42):
    filas, columnas = grilla.shape
    nueva_grilla = grilla.copy()

    rng = np.random.default_rng(seed_base + dia * 10000)
    dados = rng.random((filas, columnas))

    for f in range(filas):
        for c in range(columnas):
            estado = grilla[f, c]

            if estado == SUSCEPTIBLE:
                vecinos = 0
                if f > 0          and grilla[f-1, c] == INFECTADO: vecinos += 1
                if f < filas-1    and grilla[f+1, c] == INFECTADO: vecinos += 1
                if c > 0          and grilla[f, c-1] == INFECTADO: vecinos += 1
                if c < columnas-1 and grilla[f, c+1] == INFECTADO: vecinos += 1

                if vecinos > 0:
                    p_contagio = 1 - (1 - PROB_CONTAGIO) ** vecinos
                    if dados[f, c] < p_contagio:
                        nueva_grilla[f, c] = INFECTADO

            elif estado == INFECTADO:
                dado = dados[f, c]
                if dado < PROB_MUERTE:
                    nueva_grilla[f, c] = MUERTO
                elif dado < PROB_MUERTE + PROB_RECUPERAR:
                    nueva_grilla[f, c] = RECUPERADO

    return nueva_grilla

# estadisticas
def contar_estadisticas(grilla):
    return {
        'susceptibles': int(np.sum(grilla == SUSCEPTIBLE)),
        'infectados':   int(np.sum(grilla == INFECTADO)),
        'recuperados':  int(np.sum(grilla == RECUPERADO)),
        'muertos':      int(np.sum(grilla == MUERTO)),
    }

# simulacion completa y compartir con la paralela

def correr_simulacion(grilla_inicial=None, dias=DIAS,
                      guardar_frames=True, seed=42, verbose=True):
    if verbose:
        print(f"\n{'-'*50}")
        print(f"  Simulación SIR Secuencial (seed={seed})")
        print(f"  Grilla: {FILAS}×{COLUMNAS} | Días: {dias} | R0: {R0:.2f}")
        print(f"{'-'*50}")

    # Si no nos pasan grilla, la creamos nosotros
    grilla = grilla_inicial.copy() if grilla_inicial is not None else crear_grilla(FILAS, COLUMNAS, seed=seed)

    historial = []
    frames = []
    tiempo_inicio = time.time()

    for dia in range(dias):
        stats = contar_estadisticas(grilla)
        stats['dia'] = dia
        historial.append(stats)

        if guardar_frames and dia % 5 == 0:
            frames.append(grilla.copy())

        if verbose and dia % 30 == 0:
            print(f"  Día {dia:3d} | S:{stats['susceptibles']:7d} | "
                  f"I:{stats['infectados']:6d} | "
                  f"R:{stats['recuperados']:6d} | "
                  f"M:{stats['muertos']:5d}")

        if stats['infectados'] == 0:
            if verbose: print(f"\n  Epidemia terminada el día {dia}")
            break

        grilla = actualizar_dia(grilla, dia, seed_base=seed)

    tiempo_total = time.time() - tiempo_inicio
    if verbose:
        print(f"\n Tiempo total: {tiempo_total:.2f} segundos")
        print(f"{'-'*50}")

    return historial, frames, tiempo_total, grilla

# guardamos los valores separados
def guardar_csv(historial, nombre='resultados_secuencial.csv'):
    os.makedirs('resultados', exist_ok=True)
    ruta = os.path.join('resultados', nombre)
    with open(ruta, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['dia','susceptibles','infectados','recuperados','muertos'])
        writer.writeheader()
        writer.writerows(historial)
    #print(f"- CSV guardado: {ruta}")

# la grafica
def graficar_curvas(historial, titulo='Simulación SIR Secuencial'):
    dias        = [h['dia']          for h in historial]
    susceptibles= [h['susceptibles'] for h in historial]
    infectados  = [h['infectados']   for h in historial]
    recuperados = [h['recuperados']  for h in historial]
    muertos     = [h['muertos']      for h in historial]
    plt.figure(figsize=(10, 5))
    plt.plot(dias, susceptibles, color='steelblue',  label='Susceptibles (S)', linewidth=2)
    plt.plot(dias, infectados,   color='tomato',     label='Infectados (I)',   linewidth=2)
    plt.plot(dias, recuperados,  color='seagreen',   label='Recuperados (R)',  linewidth=2)
    plt.plot(dias, muertos,      color='gray',       label='Muertos (M)',      linewidth=1.5, linestyle='--')
    plt.title(titulo, fontsize=14)
    plt.xlabel('Día'); plt.ylabel('Número de personas')
    plt.legend(); plt.grid(alpha=0.3); plt.tight_layout()
    os.makedirs('resultados', exist_ok=True)
    plt.savefig('resultados/curvas_sir_secuencial.png', dpi=150)
    plt.show()
   # print("- Gráfica guardada.")



# de aqui se ejecuta todo
if __name__ == '__main__':
    historial, frames, tiempo, _ = correr_simulacion(seed=42)
    guardar_csv(historial)
    graficar_curvas(historial)
    #crear_animacion(frames)
    print("- Resultados en  'resultados'")