% script to simulate the networks in fig 15 of paper

clc
close all
clear all

% sA{1} is network in panel A
sA{1} = [0,0,1,0,0;
    1,0,0,1,1;
    0,1,0,0,0;
    1,1,1,0,1;
    0,0,0,1,0];

% sA{2} is a clique union of 3-cycle and 2-clique
graphs = {[0,0,1;1,0,0;0,1,0], ...
    [0,1;1,0]};
sA{2} = make_clique_union(graphs);

block_sizes = cellfun(@(G) size(G,1), graphs);
block_indices = [0, cumsum(block_sizes)];
boundaries = cumsum(block_sizes);

% --- network parameters ---
n = size(sA{1}, 1);
b = ones(n,1);
colors = lines(n);

% CTLN parameters
eps = 0.25;
delta = 2 * eps;

% gCTLN parameters are a noisy version of CTLN ones
noise = 0.5;

% random gCTLN params
% eps_vec = eps + noise * rand(1, n);         % eps + [0, noise]
% delta_vec = delta + noise * rand(1, n);     % delta + [0, noise]

% params used in fig 15 of paper
eps_vec = [0.3940, 0.5963, 0.5283, 0.4483, 0.2808];
delta_vec = [0.8901, 0.6688, 0.8039, 0.8706, 0.5524];

% times for each network, first one is a fp so less time
T = [10,50];

labels = {'graph with domination','clique union'};
for s = 1:2
    fprintf('========= %s =========\n', labels{s});
    % --- construct network and find fixed points ---
    W = graph2net(sA{s}, eps_vec, delta_vec);
    fprintf('\nFP(W,b):\n');
    FPstruct = W2FP(W, b);

    % --- loop through fixed points ---
    for k = 1:size(FPstruct.fixpts, 1)
        figure
        % --- graph ---
        subplot(1,4,1)
        plot_graph_from_W(W, colors)
        title('graph')
        axis square

        % --- weight matrix W ---
        subplot(1,4,2)
        imagesc(W)
        colormap(gca, redblue_brewer())
        maxval = max(abs(W(:) + 1));
        clim([-1 - maxval, -1 + maxval])
        title(labels{s})
        xticks(1:n); yticks(1:n)
        axis square
        cb = colorbar;
        tickvals = unique([ -1 + eps_vec(:); -1 - delta_vec(:);-1 ]);
        cb.Ticks = tickvals;
        cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
        for line_pos = boundaries(1:end-1)  % exclude final boundary (end of network)
            xline(line_pos + 0.5, 'm', 'LineWidth', 2)
            yline(line_pos + 0.5, 'm', 'LineWidth', 2)
        end
        hold off
        title('W')

        % --- dynamics FAR from fixed point ---
        fprintf('\nfixed point coordinates: [ %s ]\n', ...
            strjoin(arrayfun(@(x) sprintf('%.4f', x), FPstruct.fixpts(k,:), 'UniformOutput', false), ', '));
        % X0 = (FPstruct.fixpts(k,:) == 0) .* (0.5 + 0.3 * rand(1, n));
        % initial condition used in fig 15 of paper
        X0 = [0.5384, 0, 0.6456, 0, 0.7397];
                fprintf('initial condition X0: [ %s ]\n', ...
            strjoin(arrayfun(@(x) sprintf('%.4f', x), X0, 'UniformOutput', false), ', '));

        soln = sA2soln(sA{s}, T(s), X0, eps_vec, delta_vec, b);

        subplot(1,4,[3,4])
        plot_ratecurves(soln.X, soln.time, colors)
        axis tight
        is_core = ismember(k, FPstruct.core_idx);
        is_stable = FPstruct.stability(k);

        if is_core
            core_str = 'core';
        else
            core_str = 'non-core';
        end

        if is_stable
            stab_str = 'stable';
        else
            stab_str = 'unstable';
        end

        title(sprintf('attr %s: %s, %s', num2str(FPstruct.coreFP{k}), core_str, stab_str))
    end
end