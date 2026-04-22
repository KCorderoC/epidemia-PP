
#Simulación paralela

import numpy as np
import multiprocessing as mp
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import time
import csv
import os
import sys

# conectar con el secuencial
sys.path.append(os.path.join(os.path.dirname(__file__), '..', 'secuencial'))

from secuencial import (
    crear_grilla,
    FILAS, COLUMNAS, DIAS,
    PROB_CONTAGIO, PROB_RECUPERAR, PROB_MUERTE,
    SUSCEPTIBLE, INFECTADO, RECUPERADO, MUERTO, R0
)

def actualizar_bloque(args):
    bloque, fila_inicio, fila_fin, dados = args
    filas_bloque, columnas = bloque.shape
    nuevo_bloque = bloque.copy()

    for f_local in range(1, filas_bloque - 1):
        f_dado = f_local - 1
        for c in range(columnas):
            estado = bloque[f_local, c]
            if estado == SUSCEPTIBLE:
                vecinos = 0
                if bloque[f_local-1, c] == INFECTADO: vecinos += 1
                if bloque[f_local+1, c] == INFECTADO: vecinos += 1
                if c > 0          and bloque[f_local, c-1] == INFECTADO: vecinos += 1
                if c < columnas-1 and bloque[f_local, c+1] == INFECTADO: vecinos += 1
                if vecinos > 0:
                    p_contagio = 1 - (1 - PROB_CONTAGIO) ** vecinos
                    if dados[f_dado, c] < p_contagio:
                        nuevo_bloque[f_local, c] = INFECTADO
            elif estado == INFECTADO:
                dado = dados[f_dado, c]
                if dado < PROB_MUERTE:
                    nuevo_bloque[f_local, c] = MUERTO
                elif dado < PROB_MUERTE + PROB_RECUPERAR:
                    nuevo_bloque[f_local, c] = RECUPERADO

    resultado = nuevo_bloque[1:-1, :]
    stats_local = {
        'susceptibles': int(np.sum(resultado == SUSCEPTIBLE)),
        'infectados':   int(np.sum(resultado == INFECTADO)),
        'recuperados':  int(np.sum(resultado == RECUPERADO)),
        'muertos':      int(np.sum(resultado == MUERTO)),
    }
    return resultado, stats_local


def dividir_grilla(grilla, num_nucleos, dados_todos):
    filas = grilla.shape[0]
    tam_bloque = filas // num_nucleos
    bloques = []
    for i in range(num_nucleos):
        f_inicio = i * tam_bloque
        f_fin    = f_inicio + tam_bloque if i < num_nucleos - 1 else filas
        ghost_arriba = grilla[f_inicio-1:f_inicio] if f_inicio > 0 else grilla[0:1]
        ghost_abajo  = grilla[f_fin:f_fin+1]       if f_fin < filas else grilla[-1:]
        bloque = np.vstack([ghost_arriba, grilla[f_inicio:f_fin], ghost_abajo])
        dados_bloque = dados_todos[f_inicio:f_fin, :]
        bloques.append((bloque, f_inicio, f_fin, dados_bloque))
    return bloques


def reducir_estadisticas(lista_stats):
    total = {'susceptibles': 0, 'infectados': 0, 'recuperados': 0, 'muertos': 0}
    for stats in lista_stats:
        for key in total:
            total[key] += stats[key]
    return total


def correr_simulacion_paralela(grilla_inicial, dias=DIAS,
                                num_nucleos=4, seed=42, verbose=True):
    if verbose:
  #      print(f"{'='*52}")
        print(f"        Simulacion SIR Paralela (seed={seed})")
        print(f"Grilla: {FILAS}x{COLUMNAS} | Dias: {dias} | Nucleos: {num_nucleos}")
        print(f"R0 teorico: {R0:.2f}")
        print("-"*50)



    grilla = grilla_inicial.copy()
    historial = []
    frames = []

    tiempo_inicio = time.time()
    with mp.Pool(processes=num_nucleos) as pool:
        for dia in range(dias):

            # para guardar las estadisticas antes  de actualizar (como en secuencial)
            stats = {
                'susceptibles': int(np.sum(grilla == SUSCEPTIBLE)),
                'infectados':   int(np.sum(grilla == INFECTADO)),
                'recuperados':  int(np.sum(grilla == RECUPERADO)),
                'muertos':      int(np.sum(grilla == MUERTO)),
                'dia': dia
            }
            historial.append(stats)

            if dia % 5 == 0:
                frames.append(grilla.copy())

            if verbose and dia % 30 == 0:
                print(f"Dia {dia:3d} | S:{stats['susceptibles']:7d} | "
                      f"I:{stats['infectados']:6d} | "
                      f"R:{stats['recuperados']:6d} | "
                      f"M:{stats['muertos']:5d}")

            if stats['infectados'] == 0:
                if verbose: print(f" Epidemia terminada el dia {dia}")
                break

            # genera los num randoms y los asigna
            rng = np.random.default_rng(seed + dia * 10000)
            dados_todos = rng.random((FILAS, COLUMNAS))
            bloques = dividir_grilla(grilla, num_nucleos, dados_todos)
            resultados = pool.map(actualizar_bloque, bloques)
            grilla = np.vstack([r[0] for r in resultados])

    tiempo_total = time.time() - tiempo_inicio
    if verbose:
        print(f"- Tiempo total ({num_nucleos} nucleos): {tiempo_total:.2f} segundos")
        print(f"{'-'*50}")
    return historial, frames, tiempo_total


def validar_resultados(historial_seq, historial_par):
    print("     Comparación: Secuencial vs Paralelo")
    print("-"*50)
    dias = min(len(historial_seq), len(historial_par))
    max_diff = 0
    errores = 0
    for i in range(dias):
        for campo in ['susceptibles', 'infectados', 'recuperados', 'muertos']:
            diff = abs(historial_seq[i][campo] - historial_par[i][campo])
            if diff > max_diff: max_diff = diff
            if diff > 0:
                errores += 1
                if errores <= 3:
                    print(f"  Dia {i} [{campo}]: seq={historial_seq[i][campo]} "
                          f"par={historial_par[i][campo]} diff={diff}")
    print(f"- Dias comparados  : {dias}")
    print(f"- Diferencia maxima: {max_diff} personas")
    if max_diff == 0:
        print("- La diferencia es de 0 en todos los dias")
    else:
        print(f"Contiene una diferencia de {max_diff}")
    print("-"*50)
    return max_diff


def experimentos_scaling(grilla_inicial, seed=42):
    print("     Experimento de strong scaling")
    print("-"*50)
    nucleos_a_probar = [1, 2, 4, 8]
    resultados = []
    tiempo_base = None
    for n in nucleos_a_probar:
        max_n = mp.cpu_count()
        if n > max_n:
            print(f"tu CPU tiene {max_n} nucleos, saltando {n}...")
            resultados.append({'nucleos': n, 'tiempo': None, 'speedup': None, 'eficiencia': None})
            continue
        print(f"corriendo con {n} nucleo(s)...")
        _, _, tiempo = correr_simulacion_paralela(grilla_inicial, num_nucleos=n, seed=seed, verbose=False)
        if tiempo_base is None: tiempo_base = tiempo
        speedup    = round(tiempo_base / tiempo, 3)
        eficiencia = round(speedup / n, 3)
        resultados.append({'nucleos': n, 'tiempo': round(tiempo, 3),
                           'speedup': speedup, 'eficiencia': eficiencia})
        print(f"tiempo: {tiempo:.2f}s | speedup: {speedup}x | eficiencia: {eficiencia*100:.1f}%")
    return resultados


def guardar_csv_scaling(resultados):
    # para guardar los resultados ne la carpeta
    ruta = os.path.join(os.path.dirname(__file__), '..', 'resultados', 'scaling.csv')
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    with open(ruta, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['nucleos','tiempo','speedup','eficiencia'])
        writer.writeheader()
        writer.writerows(r for r in resultados if r['tiempo'] is not None)
 #   print(f"- CSV scaling guardado: {ruta}")


def graficar_speedup(resultados):
    validos    = [r for r in resultados if r['tiempo'] is not None]
    nucleos    = [r['nucleos']    for r in validos]
    speedup    = [r['speedup']    for r in validos]
    eficiencia = [r['eficiencia'] for r in validos]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    ax1.plot(nucleos, speedup, 'o-', color='steelblue', linewidth=2, markersize=8, label='Speed-up real')
    ax1.plot(nucleos, nucleos, '--', color='gray', linewidth=1.5, label='Ideal')
    ax1.set_title('Strong Scaling - Speed-up', fontsize=13)
    ax1.set_xlabel('Nucleos'); ax1.set_ylabel('Speed-up (x)')
    ax1.set_xticks(nucleos); ax1.legend(); ax1.grid(alpha=0.3)
    ax2.plot(nucleos, [e*100 for e in eficiencia], 's-', color='tomato', linewidth=2, markersize=8, label='Eficiencia real')
    ax2.axhline(y=100, color='gray', linestyle='--', linewidth=1.5, label='Ideal (100%)')
    ax2.set_title('Strong Scaling - Eficiencia', fontsize=13)
    ax2.set_xlabel('Nucleos'); ax2.set_ylabel('Eficiencia (%)')
    ax2.set_xticks(nucleos); ax2.legend(); ax2.grid(alpha=0.3)
    plt.tight_layout()
    ruta_img = os.path.join(os.path.dirname(__file__), '..', 'resultados', 'speedup.png')
    os.makedirs(os.path.dirname(ruta_img), exist_ok=True)
    plt.savefig(ruta_img, dpi=150)
    plt.show()
  #  print("- Grafica guardada.")


def crear_animacion_sidebyside(frames_seq, frames_par, nombre='animacion_comparacion.gif'):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    colores = ['#4CAF50', '#F44336', '#9C27B0', '#607D8B']
    cmap = ListedColormap(colores)
    n = min(len(frames_seq), len(frames_par))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5))
    fig.suptitle('Secuencial vs Paralelo', fontsize=12)
    im1 = ax1.imshow(frames_seq[0], cmap=cmap, vmin=0, vmax=3, interpolation='nearest')
    im2 = ax2.imshow(frames_par[0], cmap=cmap, vmin=0, vmax=3, interpolation='nearest')
    ax1.axis('off'); ax2.axis('off')
    leyenda = [Patch(color=colores[i], label=l) for i,l in enumerate(['S','I','R','M'])]
    fig.legend(handles=leyenda, loc='lower center', ncol=4, fontsize=9)
    def actualizar(i):
        im1.set_data(frames_seq[i]); ax1.set_title(f'Secuencial - Dia {i*5}')
        im2.set_data(frames_par[i]); ax2.set_title(f'Paralelo   - Dia {i*5}')
        return [im1, im2]
    anim = animation.FuncAnimation(fig, actualizar, frames=n, interval=100, blit=True)
    ruta = os.path.join(os.path.dirname(__file__), '..', 'resultados', nombre)
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    anim.save(ruta, writer='pillow', fps=10)
    plt.close()
    


def guardar_csv(historial, nombre='resultados_paralelo.csv'):
    ruta = os.path.join(os.path.dirname(__file__), '..', 'resultados', nombre)
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    with open(ruta, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['dia','susceptibles','infectados','recuperados','muertos'])
        writer.writeheader()
        writer.writerows(historial)
   # print(f"- CSV guardado: {ruta}")


if __name__ == '__main__':
    SEED = 42

    # se crea la grilla sola vez y se comparte con ambas simulaciones
    grilla_inicial = crear_grilla(FILAS, COLUMNAS, seed=SEED)
    print(f"Grilla inicial: {int(np.sum(grilla_inicial == 1))} infectados al inicio")

    # corro el secuencial
    from secuencial import correr_simulacion as correr_seq
    historial_seq, frames_seq, _, _ = correr_seq(grilla_inicial=grilla_inicial, seed=SEED, verbose=True)

    # corro el paralelo con la misma grilla
    historial_par, frames_par, _ = correr_simulacion_paralela(grilla_inicial, num_nucleos=4, seed=SEED)
    guardar_csv(historial_par)

    # verifico que den lo mismo
    diff = validar_resultados(historial_seq, historial_par)

    # animacion y graficas
    crear_animacion_sidebyside(frames_seq, frames_par)
    resultados_scaling = experimentos_scaling(grilla_inicial, seed=SEED)
    guardar_csv_scaling(resultados_scaling)
    graficar_speedup(resultados_scaling)

   # mensaje de la diferencia de {diff} personas")
    if diff == 0:
        print("\nResultado: las dos simulaciones coinciden (diferencia = 0)")
    else:
        print(f"\nResultado: hay diferencias (max = {diff} personas)")