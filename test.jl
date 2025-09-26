function sum_sines(n)
    total = 0.0
    for i in 1:n
        total += sin(i)
    end
    return total
end

iterations = 100_000_000

println("Rodando $iterations iterações...")

@time result = sum_sines(iterations)

println("Resultado: $result")

# Optional: Run it a second time to see the speed without compilation.
println("\nRodando uma segunda vez:")
@time result_2 = sum_sines(iterations)
println("Resultado: $result_2")
