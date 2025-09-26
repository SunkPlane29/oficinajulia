import time
import math

iterations = 100_000_000

def sum_sines(n):
    total = 0.0
    for i in range(1, n + 1):
        total += math.sin(i)
    return total

print(f"Rodando {iterations} iterações...")
start_time = time.time()
result = sum_sines(iterations)
end_time = time.time()

print(f"Resultado: {result}")
print(f"Tempo tomado: {end_time - start_time} segundos")
