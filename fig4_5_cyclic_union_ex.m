close all
clear all

% component graphs
graphs{1} = [0]; 
graphs{2} = [0,1,0; 
             1,0,0;
             0,1,0];
graphs{3} = [0,0;0,0]; 

sA = make_cyclic_union(graphs);
n = size(sA,1);

block_sizes = cellfun(@(G) size(G,1), graphs);  
block_indices = [0, cumsum(block_sizes)];

colors = lines(n);
%exchange 4 and 6 for better visualization
tmp = colors(4, :);
colors(4, :) = colors(6, :);
colors(6, :) = tmp;

% parameters
theta = 1;
b = theta*ones(n,1);
T = 100; % running time

% first parameter set is the CTLN (scalars)
epsilons{1} = .25;
deltas{1} = 2*epsilons{1};

%gCTLN
noise = 0.7; %generate the gCTLN as a noisy version of the CTLN

% second parameter set is gCTLN (vector)
% epsilons{2} = rand(1, n) * (0.5 - 0.05) + 0.05;  % values in [0.05, 0.5]
% deltas{2}   = rand(1, n) * (0.5 - 0.05) + 0.05; 

% gCTLN parameters used in fig 5
epsilons{2} = [0.2442, 0.2731, 0.1623, 0.4505, 0.1106, 0.1040];
deltas{2}   = [0.4521, 0.3439, 0.0681, 0.2771, 0.4525, 0.2236];

figure(1)
set(gcf, 'Position', [1 346 1440 341])  % wider to fit more subplots

% initial conditions to converge FAST (used in fig 5)
initial_conditions{1,1} = [ ...
    0.3447; ...
    0.0862; ...
    0.0685; ...
    0.3711; ...
    0.3218; ...
    0.0079 ];

initial_conditions{2,1} = [ ...
    0.4047; ...
    0.0565; ...
    0.0218; ...
    0.3935; ...
    0.0862; ...
    0.3390 ];

initial_conditions{3,1} = [ ...
    0.3058; ...
    0.2421; ...
    0.2430; ...
    0.0604; ...
    0.3843; ...
    0.0599 ];

initial_conditions{4,1} = [ ...
    0.3383; ...
    0.1543; ...
    0.2004; ...
    0.0808; ...
    0.0736; ...
    0.4051 ];

initial_conditions{1,2} = [ ...
    0.3769; ...
    0.0718; ...
    0.0449; ...
    0.3453; ...
    0.3758; ...
    0.0805 ];

initial_conditions{2,2} = [ ...
    0.3949; ...
    0.0610; ...
    0.0384; ...
    0.2500; ...
    0.0858; ...
    0.4916 ];

initial_conditions{3,2} = [ ...
    0.3448; ...
    0.2358; ...
    0.2195; ...
    0.0860; ...
    0.4211; ...
    0.0655 ];

initial_conditions{4,2} = [ ...
    0.2433; ...
    0.1699; ...
    0.1650; ...
    0.0562; ...
    0.0242; ...
    0.5979 ];

labels = {'CTLN', 'gCTLN'};
for j = 1:numel(epsilons)
    % fixed points and connectivity matrix
    W = graph2net(sA, epsilons{j}, deltas{j});
    fprintf('========= %s =========\n', labels{j});
    fprintf('FP(W,b):\n');
    FPstruct = W2FP(W, b);

    FPblocks = cell(1, numel(block_sizes));

    for k = 1:numel(block_sizes)
        idx = (block_indices(k)+1):block_indices(k+1);  % row/col indices for block k
        W_block = W(idx, idx); % extract submatrix
        b_block = b(idx); 
        fprintf('FP(W_%d,b):\n', k);
        FPblocks{k} = W2FP(W_block, b_block);
    end

    % plot matrix
    subplot(2,6,1 + (j-1)*6)
    imagesc(W)
    colormap(gca, redblue_brewer())
    % set color axis so that -1 maps to center of colormap
    maxval = max(abs(W(:) + 1));  % distance from -1 to min/max
    clim([-1 - maxval, -1 + maxval])
    title(labels{j})
    xticks(1:n); yticks(1:n)
    axis square
    cb = colorbar;
    tickvals = unique([ -1 + epsilons{j}(:); -1 - deltas{j}(:) ]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    tickvals = unique([ -1 + epsilons{j}(:); -1 - deltas{j}(:) ]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    
    % plot graph
    subplot(2,6,2 + (j-1)*6)
    plot_graph_from_W(W, colors)
    axis off
    title('graph from W')

    % initial conditions near two fixed points
    num_corefixpts = size(FPstruct.corefixpts, 1);
    num_to_plot = min(num_corefixpts, 4); % plot up to 4

    for i = 1:num_to_plot
        % uncomment line below to use random perturbations of fixed points
        % as initial conditions
        %initial_conditions{i,j} = FPstruct.corefixpts(i,:)' + 0.1*rand(n,1);
        X0 = initial_conditions{i,j};
        soln = sA2soln(sA, T, X0, epsilons{j}, deltas{j}, theta);
        subplot(2,6,i+2 + (j-1)*6)
        plot_ratecurves(soln.X, soln.time, colors)
        if j == 1
            title(sprintf('attractor %d', i));
        end
        xlim([0 T])
        axis tight
    end
end

