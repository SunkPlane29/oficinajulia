begin
    using Printf, Statistics, Plots
end

begin

# --- Model Parameters ---
L = 8                  # Lattice size (LxL)
N = L * L               # Total number of spins
J = 1.0                 # Ferromagnetic coupling
h = 0.0                 # External magnetic field

"""
Calculates the total energy and magnetization of the lattice.
This is slow and only used for initialization.
"""
function calculate_totals(spins::Matrix{Int})
    E = 0.0
    M = 0.0
    for i in 1:L
        for j in 1:L
            # Neighbors with periodic boundary conditions
            top    = spins[mod1(i-1, L), j]
            bottom = spins[mod1(i+1, L), j]
            left   = spins[i, mod1(j-1, L)]
            right  = spins[i, mod1(j+1, L)]
            
            # Energy contribution from this spin's bonds
            E -= J * spins[i, j] * (top + bottom + left + right)
            M += spins[i, j]
        end
    end
    # Divide by 2 to correct for double-counting each bond
    return E / 2.0, M
end


function run_simulation(T::Float64)
    # --- Simulation Parameters ---
    # Reduced steps for faster plotting, increase for more accuracy
    equilibration_steps = 50000
    measurement_steps = 200000

    # --- Initialization ---
    # Start with a random configuration of spins (+1 or -1)
    spins = rand([-1, 1], L, L)
    
    # Calculate initial energy and magnetization
    E, M = calculate_totals(spins)

    # --- Monte Carlo Simulation ---
    
    # 1. Equilibration Phase (let the system settle, no measurements)
    for _ in 1:equilibration_steps
        for _ in 1:N # One Monte Carlo Step per Site (MCSS)
            # Pick a random spin to try flipping
            i, j = rand(1:L), rand(1:L)
            
            # Find neighbors with periodic boundary conditions
            top    = spins[mod1(i-1, L), j]
            bottom = spins[mod1(i+1, L), j]
            left   = spins[i, mod1(j-1, L)]
            right  = spins[i, mod1(j+1, L)]
            
            # Calculate the change in energy if this spin were flipped
            # This is much faster than recalculating the total energy
            delta_E = 2.0 * J * spins[i, j] * (top + bottom + left + right) + 2.0 * h * spins[i, j]

            # Metropolis acceptance rule
            if delta_E < 0 || rand() < exp(-delta_E / T)
                # Accept the flip
                spins[i, j] *= -1
                E += delta_E
                M += 2.0 * spins[i, j]
            end
        end
    end
    
    # 2. Measurement Phase
    E_sum = 0.0
    M_sum = 0.0
    E2_sum = 0.0
    M2_sum = 0.0
    
    for _ in 1:measurement_steps
        for _ in 1:N # One MCSS
            i, j = rand(1:L), rand(1:L)
            
            top    = spins[mod1(i-1, L), j]
            bottom = spins[mod1(i+1, L), j]
            left   = spins[i, mod1(j-1, L)]
            right  = spins[i, mod1(j+1, L)]

            delta_E = 2.0 * J * spins[i, j] * (top + bottom + left + right) + 2.0 * h * spins[i, j]
            
            if delta_E < 0 || rand() < exp(-delta_E / T)
                spins[i, j] *= -1
                E += delta_E
                M += 2.0 * spins[i, j]
            end
        end
        
        # Accumulate values for averaging
        E_sum += E
        M_sum += abs(M) # Use absolute value for magnetization below Tc
        E2_sum += E^2
        M2_sum += M^2
    end

    # --- Calculate and Return Final Averages ---
    avg_E = E_sum / measurement_steps
    avg_M = M_sum / measurement_steps
    
    # Fluctuations give us the specific heat and susceptibility
    specific_heat = (E2_sum/measurement_steps - avg_E^2) / (N * T^2)
    susceptibility = (M2_sum/measurement_steps - avg_M^2) / (N * T)
    
    return avg_E/N, avg_M/N, specific_heat, susceptibility
end

# --- Main Program Execution ---
function main()
    # Arrays to store results
    temperatures = range(1.0, 4.0, length=50)
    magnetizations = zeros(Float64, length(temperatures))
    specific_heats = zeros(Float64, length(temperatures))

    println("Running 2D Ising Model Simulation over a range of temperatures...")
    @printf "Lattice Size: %d x %d\n" L L
    println("-------------------------------------------")

    Threads.@threads for i in eachindex(temperatures)
        _, avg_M, C, _ = run_simulation(temperatures[i])
        
        # Store results
        magnetizations[i] = avg_M
        specific_heats[i] = C
    end
    
    println("-------------------------------------------")
    println("Simulation complete. Generating plots...")

    # Create plots
    p1 = plot(temperatures, magnetizations,
        xlabel="Temperature (T)",
        ylabel="Magnetization per Spin <|M|>",
        title="Magnetization vs. Temperature",
        label=false, marker=:circle, mc=:blue, markerstrokecolor=:blue)

    p2 = plot(temperatures, specific_heats,
        xlabel="Temperature (T)",
        ylabel="Specific Heat (Cv)",
        title="Specific Heat vs. Temperature",
        label=false, marker=:circle, mc=:red, markerstrokecolor=:red)

    # Display the plots in a single window
    display(plot(p1, p2, layout = (2, 1), size=(800, 600)))
end

end

main()