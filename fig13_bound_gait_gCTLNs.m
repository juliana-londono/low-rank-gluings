% script to simulate the 'bound' gait as a CTLN and as a gCTLN

close all
clear all

% components
n2clique = [0,1;1,0];
graphs = {n2clique,[0],n2clique,[0]};

% glued network
sA = make_cyclic_union(graphs);
n = size(sA,1);

block_sizes = cellfun(@(G) size(G,1), graphs); 
block_indices = [0, cumsum(block_sizes)];
limb_nodes = [1,2,4,5];

% colors
colors = [0,        0.2874,   0.6266;
          0,        0.3475,   0.6668;
          0.7460,   0.2094,   0.1296;
          1.0000,   0.6048,   0.0853;
          1.0000,   0.6885,   0.1326;
          0.4188,   0.0459,   0.5356];

% parameters
theta = 1;
T = 50;

% CTLN parameters
epsilons{1} = 0.3;
deltas{1} = 0.8;

% gCTLN is a noisy version of CTLN
noise = 0.3;

epsilons_gCTLN = epsilons{1}*ones(1, n);
epsilons_gCTLN([1,2]) = epsilons{1} + noise;
epsilons{2} = epsilons_gCTLN;

deltas_gCTLN = deltas{1}*ones(1, n);
deltas_gCTLN([1,2]) = deltas{1} + noise;
deltas{2} = deltas_gCTLN;

b = theta*ones(n,1); % external input

figure(1)
set(gcf, 'Position', [1 346 1440 341])  % wider to fit more subplots

labels = {'CTLN', 'gCTLN'};
for j = 1:numel(epsilons)
    % fixed points and connectivity matrix
    W = graph2net(sA, epsilons{j}, deltas{j});
    fprintf('========= %s =========\n', labels{j});
    FPstruct = W2FP(W, b);

    FPblocks = cell(1, numel(block_sizes));

    for k = 1:numel(block_sizes)
        idx = (block_indices(k)+1) : block_indices(k+1);  % row/col indices for block k
        W_block = W(idx, idx);        % extract submatrix
        b_block = b(idx);             % corresponding b
        fprintf('FP of tau_%d:\n', k);
        FPblocks{k} = W2FP(W_block, b_block);
    end

    num_corefixpts = size(FPstruct.corefixpts, 1);
    num_to_plot = min(num_corefixpts, 4);
    n_cols = 2 + num_to_plot;   % total columns for this parameter set

    % panel 1: weight matrix
    subplot(2, n_cols, 1 + (j-1)*n_cols)
    imagesc(W)
    colormap(gca, redblue_brewer())
    maxval = max(abs(W(:) + 1));
    clim([-1 - maxval, -1 + maxval])
    title(labels{j})
    xticks(1:n); yticks(1:n)
    axis square
    cb = colorbar;
    tickvals = unique([ -1 + epsilons{j}(:); -1 - deltas{j}(:) ]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);

    % panel 2: graph
    subplot(2, n_cols, 2 + (j-1)*n_cols)
    plot_graph_from_W(W, colors)
    axis off
    title('graph from W')

    % panels 3..(2+num_to_plot): attractors
    for i = 1:num_to_plot
        X0 = FPstruct.corefixpts(i,:)' + 0.2*rand(n,1);
        soln = sA2soln(sA, T, X0, epsilons{j}, deltas{j}, theta);
        subplot(2, n_cols, 2+i + (j-1)*n_cols)
        plot_ratecurves(soln.X(:,limb_nodes), soln.time, colors(limb_nodes,:))
        title(['Attractor: ' mat2str(FPstruct.coreFP{i})])
        xlim([0 T])
        axis tight
    end
end
