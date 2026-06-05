% script to illustrate that uniform in-degree does not hold for gCTLNs
clc
close all
clear all

% 4 cycle with two outgoing edges
sA = [0,0,0,1,0;
    1,0,0,0,0;
    0,1,0,0,0;
    0,0,1,0,0;
    0,1,0,1,0;];

n = size(sA, 1);
b = ones(n,1);
colors = lines(n);

% parameters

% CTLN parameters
eps{1} = 0.25;
delta{1} = 2 * eps{1};

% gCTLN params are random eps and delta vectors between 0.05 and 0.80
% eps_vec   = (0.05 + (0.80-0.05)*rand(1,n));
% delta_vec = (0.05 + (0.80-0.05)*rand(1,n));

% % e(2) and e(4) big!
% eps_vec(2) = 1.2; eps_vec(4) = 0.89
% % d(1) and d(3) small!
% delta_vec(2) = 0.01; delta_vec(4) = 0.12
% eps{2} = eps_vec; delta{2} = delta_vec;

% parameters used in fig 17 of paper
eps{2} = [0.06  0.92  0.67  0.89  0.44];
delta{2} = [0.69  0.01  0.73  0.12  0.43];

T = 100; % simulation time

labels = {'CTLN','gCTLN'};
for k = 1:2
    fprintf('=== %s ===\n', labels{k});
    W_mats{k} = graph2net(sA, eps{k}, delta{k});
    FPstructs{k} = W2FP(W_mats{k}, b);
    num_attractors(k) = numel(FPstructs{k}.coreFP);
end

figure
max_cols = 1 + max(num_attractors);
t = tiledlayout(2, max_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:2
    W_temp = W_mats{k};
    FPstruct = FPstructs{k};

    % --- plot W ---
    nexttile((k-1)*max_cols + 1)
    imagesc(W_temp)
    colormap(gca, redblue_brewer())
    maxval = max(abs(W_temp(:) + 1));
    clim([-1 - maxval, -1 + maxval])
    xticks(1:n); yticks(1:n)
    axis square
    cb = colorbar;
    tickvals = unique([-1 + eps{k}(:); -1 - delta{k}(:);-1]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    title(sprintf('W_%d (%s)', k, labels{k}))

    % --- plot attractors ---
    for j = 1:num_attractors(k)
        X0 = FPstruct.corefixpts(j,:)' + 0.1 * rand(n,1);
        soln = sA2soln(sA, T, X0, eps{k}, delta{k}, b);
        nexttile((k-1)*max_cols + 1 + j)
        plot_ratecurves(soln.X, soln.time, colors)
        xlim([0 T])
        axis tight
        title(sprintf('attr %s', num2str(FPstruct.coreFP{j})))
    end
end