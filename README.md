# Simulación de Epidemia SIR (Secuencial vs Paralelo)

Este proyecto simula la propagación de una epidemia  utilizando el modelo SIR en una grilla 2D.  
Se implementaron dos versiones: una secuencial y otra paralela, con el objetivo de comparar resultados y rendimiento.

---

## Descripción del proyecto

La simulación representa una población donde cada celda puede estar en uno de los siguientes estados:

- S: Susceptible
- I: Infectado
- R: Recuperado
- M: Muerto

A lo largo del tiempo (días), los individuos cambian de estado según probabilidades de contagio, recuperación y muerte.

---

## Tecnologías que utilicé

- Python
- NumPy
- Multiprocessing
- Matplotlib

---

## Cómo ejecutar

1. Clonar el repositorio o descargar el proyecto
2. Ir a la carpeta `paralelo`
3. Ejecutar:

```bash
python paralelo.py 
```

## Resultados

- Ambas simulaciones (secuencial y paralela) producen los mismos resultados.
- Resultado final: ambas simulaciones coinciden (diferencia = 0)
- La epidemia termina alrededor del día 193.

## Los archivos generados

El programa genera automáticamente los siguientes archivos:

- animacion_comparacion.gif → este es la comparación visual entre la simulación secuencial y paralela
- curvas_sir_secuencial.png → el gráfico de las curvas S, I y R a lo largo del tiempo
- resultados_secuencial.csv → datos de la simulación secuencial
- resultados_paralelo.csv → datos de la simulación paralela
- scaling.csv → resultados del análisis de rendimiento
- speedup.png → gráfica del speedup y eficiencia

## 🧠 Conclusión

El modelo SIR permitió simular correctamente la propagación de una epidemia en una población. Se comprobó que la versión paralela produce los mismos resultados que la secuencial, con una diferencia igual a 0, lo que valida su correcta implementación.

Sin embargo, el uso de paralelismo no mejoró significativamente el rendimiento en este caso, debido al costo adicional de gestión de procesos. Aun así, el proyecto demuestra cómo aplicar técnicas de computación paralela y analizar su impacto en problemas reales.

## Katerin Cordero Cubilete 2024-1575
<!-- <º)))>< -->