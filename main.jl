using Plots, Statistics, LinearAlgebra

function integrand(theta)
    return exp(-sum(theta.^2))
end

function prior(theta)
    if all(-1.0 .< theta .< 1.0)
        return 1.0
    else
        return 0.0
    end
end

function target_distribution(theta)
    return integrand(theta) * prior(theta)
end

function metropolis_hastings_4Dint(n_samples, initial_theta, proposal_width)
    samples = zeros(n_samples, 4)
    samples[1, :] = initial_theta

    for i in 2:n_samples
        current_sample = samples[i - 1, :]

        proposal = current_sample + randn(4) * proposal_width

        p_proposal = target_distribution(proposal)
        p_current = target_distribution(current_sample)

        if p_current == 0.0
            acceptance_prob = 1.0
        else
            acceptance_prob = min(1.0, p_proposal / p_current)
        end

        if rand() < acceptance_prob
            samples[i, :] = proposal
        else
            samples[i, :] = current_sample
        end
    end

    return samples
end

n_samples = 2_000_000
burn_in = 100_000
initial_theta = zeros(4)
proposal_width = 1.0

println("Running Metropolis-Hastings sampling...")
samples = metropolis_hastings_4Dint(n_samples, initial_theta, proposal_width)
println("Sampling completed.")

valid_samples = samples[burn_in+1:end, :]

# 1. Get the integrand value for each (non-uniform) sample
f_values = integrand.(eachrow(valid_samples))

# 2. Calculate the mean of the RECIPROCAL of the f_values
mean_of_reciprocals = mean(1.0 ./ f_values)

# 3. Apply the Harmonic Mean Estimator formula
volume = 16.0
integral_estimate = volume / mean_of_reciprocals

println("Estimated integral: ", integral_estimate)