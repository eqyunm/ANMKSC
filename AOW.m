function [final_Kernel_selection, all_particle_positions, all_global_best_positions, ...
          all_global_best_fitness, iteration, time] = AOW(Kernel, numclass, Y, z, num_views, m, w, c1, c2)
% AOW  Adaptive Omics Weighting via PSO-based multi-kernel selection.
%
%   Selects one Gaussian kernel per view using Particle Swarm Optimization.
%   The fitness of each particle is the log-rank p-value obtained by running
%   LGMKC on the assembled kernel combination.
%
%   Inputs:
%     Kernel    - cell array (num_views x num_kernels) of pre-computed kernels
%     numclass  - number of clusters
%     Y         - survival data matrix [time, event] (n x 2)
%     z         - initial cluster seed indices (used by litekmeans)
%     num_views - number of omics views
%     m         - unused (kept for interface compatibility)
%     w         - inertia weight
%     c1        - cognitive acceleration coefficient
%     c2        - social acceleration coefficient
%
%   Outputs:
%     final_Kernel_selection    - best kernel index per view
%     all_particle_positions    - position history (iterations x particles x views)
%     all_global_best_positions - global best history (iterations x views)
%     all_global_best_fitness   - global best fitness history
%     iteration                 - total iterations executed
%     time                      - elapsed wall-clock time (seconds)

tic;

% --- Parameter settings ---
num_particles        = 40;  % number of particles
max_iterations       = 40;  % maximum number of iterations
stagnation_threshold = 5;   % early-stopping patience (iterations without improvement)

% --- Initialize particle swarm ---
particles_position = zeros(num_particles, num_views);  % kernel index per view
particles_velocity = rand(num_particles, num_views);   % initial velocities
personal_best      = particles_position;               % personal best positions
global_best        = [];                               % global best position
consecutive_stagnation = 0;

personal_best_fitness = zeros(1, num_particles);
global_best_fitness   = -inf;

all_particle_positions    = zeros(max_iterations+1, num_particles, num_views);
all_global_best_positions = zeros(max_iterations+1, num_views);

% --- Initialize particles and evaluate initial fitness ---
for g = 1:num_particles
    particles_position(g, :) = random_kernel_selection(num_views, 20);
    fitness = compute_fitness(particles_position(g, :), num_views, numclass, Kernel, Y, z);
    personal_best_fitness(g) = fitness;
    personal_best(g, :)      = particles_position(g, :);
    if isempty(global_best) || (fitness < global_best_fitness && fitness > 0 && isreal(fitness))
        global_best         = particles_position(g, :);
        global_best_fitness = fitness;
    end
end

all_particle_positions(1, :, :)  = particles_position;
all_global_best_positions(1, :)  = global_best;
all_global_best_fitness(1)       = global_best_fitness;
previous_global_best             = global_best;

% --- PSO main loop ---
for iteration = 1:max_iterations
    for g = 1:num_particles
        % Velocity update (standard PSO)
        particles_velocity(g, :) = w  * particles_velocity(g, :) ...
            + c1 * rand() * (personal_best(g, :) - particles_position(g, :)) ...
            + c2 * rand() * (global_best         - particles_position(g, :));

        % Clamp velocity to [-1, 1]
        particles_velocity(g, :) = min(max(particles_velocity(g, :), -1), 1);

        % Update position; enforce integer values in [1, 20]
        particles_position(g, :) = round(particles_position(g, :) + particles_velocity(g, :));
        particles_position(g, :) = max(particles_position(g, :), 0);
        for i = 1:num_views
            if particles_position(g, i) == 0,  particles_position(g, i) = 1;  end
            if particles_position(g, i) == 21, particles_position(g, i) = 20; end
        end

        fitness = compute_fitness(particles_position(g, :), num_views, numclass, Kernel, Y, z);

        % Update personal best
        if fitness < personal_best_fitness(g) && fitness > 0 && isreal(fitness)
            personal_best(g, :)      = particles_position(g, :);
            personal_best_fitness(g) = fitness;
        end

        % Update global best
        if fitness < global_best_fitness && fitness > 0 && isreal(fitness)
            global_best         = particles_position(g, :);
            global_best_fitness = fitness;
        end
    end

    all_particle_positions(iteration+1, :, :)  = particles_position;
    all_global_best_positions(iteration+1, :)  = global_best;
    all_global_best_fitness(iteration+1)       = global_best_fitness;

    % Stagnation check
    if iteration > 1 && isequal(global_best, previous_global_best)
        consecutive_stagnation = consecutive_stagnation + 1;
    else
        consecutive_stagnation = 0;
    end
    previous_global_best = global_best;

    % Early stopping
    if consecutive_stagnation >= stagnation_threshold
        [~, final_Kernel_selection] = compute_fitness(global_best, num_views, numclass, Kernel, Y, z);
        break;
    end
end

time = toc;

% =========================================================================
% Nested functions
% =========================================================================

function [fitness, KH_best] = compute_fitness(particle, num_views, numclass, Kernel, Y, z)
% Assemble the combined kernel from the particle's kernel selections, run
% LGMKC, and return the best log-rank p-value as fitness (lower is better).
    KH = zeros(size(Kernel{1,1}, 1), size(Kernel{1,1}, 1), num_views);
    for i1 = 1:num_views
        KH(:,:,i1) = Kernel{i1, particle(i1)};
    end
    KH = kcenter(KH);
    KH = knorm(KH);

    KernelWeight        = ones(1, num_views) / num_views;
    avgKer              = sumKbeta(LocalKernelCalculation(KH, 0.05), KernelWeight);
    BaseValue           = norm(avgKer, 'fro')^2;
    RegularizationValue = 1e-4 * BaseValue;
    Alpha_T             = 0;
    Beta_T              = 2.^[-2, 2, 4];
    NNRate              = [0.01, 0.03, 0.11];
    SampleNum           = size(KH, 1);
    LowRankRate         = 0.05;
    LargestIteration    = 15;
    acc    = 1;
    KH_best = KH;

    for IRate = 1:length(NNRate)
        [KHL, M1] = LGMKCPreprocessFinal(KH, NNRate(IRate));
        for IBeta = 1:length(Beta_T)
            InputKnum = max(2*numclass, round(LowRankRate * SampleNum));
            [~, Z, ~, ~] = LGMKCNew(KHL, M1, RegularizationValue, Alpha_T, Beta_T(IBeta), ...
                                     zeros(SampleNum), LargestIteration, InputKnum);
            Z = Z .* (Z > 0);
            [U7]         = baseline_spectral_onkernel(abs((Z + Z')/2), numclass);
            U_normalized = U7 ./ repmat(sqrt(sum(U7.^2, 2)), 1, numclass);
            indx         = litekmeans(U_normalized, numclass, 'MaxIter', 100, ...
                                      'Start', z, 'Replicates', 30);
            group1       = num2cell(num2str(indx));
            [p]          = MatSurv(Y(:,1), Y(:,2), group1, 'CensorLineLength', 0, ...
                                   'LineWidth', 1.2, 'CensorLineWidth', 1, 'NoPlot', 'true');
            if p < acc
                acc     = p;
                KH_best = KH;
            end
        end
    end
    fitness = acc;
end

function sel = random_kernel_selection(num_views, max_kernels)
% Randomly initialize one kernel index per view in [1, max_kernels].
    sel = zeros(1, num_views);
    for v = 1:num_views
        sel(v) = randi([1, max_kernels]);
    end
end

end
