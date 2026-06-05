% script to show domination in a composite linear chain (edges forward from
% all nodes in a component to the next)

close all
clear all

% components
graphs{1} = [0, 1, 0;
             0, 0, 1;
             1, 0, 0];

graphs{2} = [0, 1;
             1, 0];

graphs{3} = [0];

graphs{4} = [0, 0, 1, 1;
             1, 0, 0, 1;
             0, 1, 0, 1;
             1, 1, 1, 0];

% glued network
sA = make_composite_linear_chain(graphs);
n = size(sA, 1);

block_sizes = cellfun(@(G) size(G, 1), graphs);  % number of nodes per subgraph
block_indices = [0, cumsum(block_sizes)];        % to get index ranges

colors = lines(n);

% parameters
theta = 1;
T = 75;

% random gCTLN params
% epsilons = rand(1, n) * (0.3 - 0.2) + 0.2;  % values in [0.05, 0.5]
% deltas   = rand(1, n) * (0.6 - 0.4) + 0.4;

% params used in fig 14

% epsilons vector
epsilons = [0.5302, 0.5943, 0.4045, 0.2251, ...
            0.8557, 0.1198, 0.1399, 0.1707, ...
            0.1915, 0.5778];

% deltas vector
deltas = [0.5377, 0.0943, 0.8415, 0.6694, ...
          0.6772, 0.1039, 0.7814, 0.8442, ...
          0.8867, 0.7801];

b = theta*ones(n,1); % external input

% fixed points and connectivity matrix
W = graph2net(sA, epsilons, deltas);
fprintf('\nFP(W,b):\n');
FPstruct = W2FP(W, b);

% determine how many attractors to plot
num_corefixpts = size(FPstruct.corefixpts, 1);
num_to_plot = min(num_corefixpts, 4);

% ---- PLOTTING ----
figure(1)
num_tiles = 2 + num_to_plot;  % W, graph, attractors
t = tiledlayout(1, num_tiles, 'TileSpacing', 'compact', 'Padding', 'compact');

% W matrix
nexttile
imagesc(W)
colormap(gca, redblue_brewer())
maxval = max(abs(W(:) + 1));
clim([-1 - maxval, -1 + maxval])
title('generalized CTLN')
xticks(1:n); yticks(1:n)
axis square
cb = colorbar;
tickvals = unique([-1 + epsilons(:); -1 - deltas(:); -1]);
cb.Ticks = tickvals;
cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);

% pink separator lines between components
hold on
for k = 2:length(block_indices)-1
    bline = block_indices(k);
    plot([bline+0.5, bline+0.5], [0.5, n+0.5], 'm', 'LineWidth', 1.5)
    plot([0.5, n+0.5], [bline+0.5, bline+0.5], 'm', 'LineWidth', 1.5)
end
hold off

% graph from W
nexttile
plot_graph_from_W(W, colors)
axis off
title('graph from W')

% attractors
for i = 1:num_to_plot
    nexttile
    X0 = zeros(n,1);
    X0([1]) = 0.1;
    soln = sA2soln(sA, T, X0, epsilons, deltas, theta);
    plot_ratecurves(soln.X, soln.time, colors)
    title(sprintf('attractor %d', i))
    xlim([0 T])
    axis tight
end