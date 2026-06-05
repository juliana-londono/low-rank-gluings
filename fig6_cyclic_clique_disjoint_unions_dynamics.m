% script to compare the dynamics of three gluings in gCTLN: cyclic, clique
% and disjoint union

close all
clear all

% component graphs
graphs{1} = [0];
graphs{2} = [0, 1, 0;
    0, 0, 1;
    1, 0, 0];
graphs{3} =[0,1;
    1,0];

block_sizes = cellfun(@(G) size(G,1), graphs);
boundaries = cumsum(block_sizes);

% glued networks
sA{1} = make_cyclic_union(graphs);
sA{2} = make_clique_union(graphs);
sA{3} = make_disjoint_union(graphs);

labels = {'cyclic union', 'clique union', 'disjoint union'};

n = size(sA{1}, 1);
b = ones(n,1);
colors = lines(n);
colors(6,:) = [203,87,122]/255; %change for better visualization

% CTLN parameters
eps = 0.25;
delta = 2 * eps;

% gCTLN is a noisy version of the CTLN
noise = 0.3;

%eps_vec = eps + noise * (2*rand(1,n) - 1)    % eps ± noise
%delta_vec = delta + noise * (2*rand(1,n) - 1) % delta ± noise

% parameters for figure 6 of paper
eps_vec = [0.2433, 0.0822, 0.0857, 0.2721, 0.4073, 0.1585];
delta_vec = [0.4767, 0.5836, 0.7504, 0.2969, 0.6294, 0.5466];

T = 60; % simulation time

for i=1:numel(sA)
    disp(labels{i})
    W = graph2net(sA{i}, eps, delta);
    FPstruct = W2FP(W, b);

    rows = 2*numel(FPstruct.coreFP);
    cols = 2;

    figure(i)
    % --- W plot ---
    subplot(rows,cols,1)
    imagesc(W)
    colormap(gca, redblue_brewer())
    % set color axis so that -1 maps to center of colormap
    maxval = max(abs(W(:) + 1));  % distance from -1 to min/max
    clim([-1 - maxval, -1 + maxval])
    xticks(1:n); yticks(1:n)
    axis square
    cb = colorbar;
    tickvals = unique([-1 + eps; -1 - delta]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    hold on
    for bline = boundaries(1:end-1)
        plot([bline+0.5, bline+0.5], [0.5, n+0.5], 'm', 'LineWidth', 1.5)
        plot([0.5, n+0.5], [bline+0.5, bline+0.5], 'm', 'LineWidth', 1.5)
    end
    hold off
    title('W (CTLN)')
    % --- attractor rows ---
    for j =1:numel(FPstruct.coreFP)
        X0 = FPstruct.corefixpts(j,:)' + 0.1 * rand(n,1);
        soln = sA2soln(sA{i}, T, X0, eps, delta, b);
        subplot(rows, cols, 2*j)
        plot_ratecurves(soln.X, soln.time, colors)
        xlim([0 T])
        axis tight
        title(['attractor',num2str(j)])
    end

    % gCTLN rows:
    W = graph2net(sA{i}, eps_vec, delta_vec);
    FPstruct = W2FP(W, b);

    % --- W plot ---
    subplot(rows,cols,2*numel(FPstruct.coreFP)+1)
    imagesc(W)
    colormap(gca, redblue_brewer())
    % set color axis so that -1 maps to center of colormap
    maxval = max(abs(W(:) + 1));  % distance from -1 to min/max
    clim([-1 - maxval, -1 + maxval])
    xticks(1:n); yticks(1:n)
    axis square
    cb = colorbar;
    tickvals = unique([-1 + eps_vec(:); -1 - delta_vec(:)]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    hold on
    for bline = boundaries(1:end-1)
        plot([bline+0.5, bline+0.5], [0.5, n+0.5], 'm', 'LineWidth', 1.5)
        plot([0.5, n+0.5], [bline+0.5, bline+0.5], 'm', 'LineWidth', 1.5)
    end
    hold off
    title('W (gCTLN)')

    % --- attractor rows ---
    for j =1:numel(FPstruct.coreFP)
        X0 = FPstruct.corefixpts(j,:)' + 0.1 * rand(n,1);
        soln = sA2soln(sA{i}, T, X0, eps_vec, delta_vec, b);
        subplot(rows, cols,2*numel(FPstruct.coreFP)+2*j)
        plot_ratecurves(soln.X, soln.time, colors)
        xlim([0 T])
        axis tight
        title(['attractor',num2str(j)])
    end

end