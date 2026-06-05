% script to plot rate curves for transitions between swimming directions
% attractors

clc
clear all

% my_seed = randi([1, 4294967295]); % random seed
% seeds that reproduce results in paper: 2584556540, 1328581769,
% 2008396287, 1123126437
my_seed = 1123126437;
rng(my_seed); % initialize the random number generator with this seed

sA = [0,0,1,0,0,1;
    1,0,0,1,0,0;
    0,1,0,0,1,0;
    0,0,1,0,0,1;
    1,0,0,1,0,0;
    0,1,0,0,1,0];
n = size(sA,1);
b = ones(n,1);

neuron_labels = {'1.up', '2.left', '3.front', '4.down', '5.right', '6.back'};
colors = (1/255)*[166,206,227;... %baby blue, 1
    178,223,138;...%light green, 2
    251,154,153;...%pink, 3
    31,120,180;...%blue, 4
    51,160,44;...%green, 5
    227,26,28]; %red, 6

% CTLN parameters
eps_cell{1}   = 0.4; 
delta_cell{1} = 0.75;

% gCTLN params are a noisy version of the CTLN ones
% noise = 0.3;
% eps_vec = e + noise * (2*rand(1,n) - 1)
%delta_vec = d + noise * (2*rand(1,n) - 1)

% parameters used in paper:
eps_cell{2} = [0.2685, 0.3427, 0.1946, 0.4420, 0.3810, 0.5312];
delta_cell{2} = [0.5188, 0.3951, 0.2634, 0.5666, 0.6673, 0.4541];

labels = {'CTLN', 'gCTLN'};

% % pulses, the same for both
% % init conditions
X0 = 0.01*rand(n,1);
X0([1,2,3]) = 0.2; % init attr

% pulses
pulsed_neurons = [6,5,3,4,2,6,5];
no_pulses = length(pulsed_neurons);
p = 1.3; % pulse duration
a = 1.5; % pulse height
T = [70, p, 100, p, 65, p, 120, p, 60, p, 80, p, 60, p, 50];

theta = 1*ones(n,length(T));
for j = 1:no_pulses
    theta(pulsed_neurons(j), 2*j) = a;
end

t_axis = zeros(1, 2 * size(theta, 2) + 1);
pulse  = zeros(1, 2 * size(theta, 2));

t_axis(1) = 0;
for i=1:size(theta,2)
    t_axis(2*i) = sum(T(1:i));
    t_axis(2*i+1) = sum(T(1:i));
    pulse(2*i-1) = max(theta(:,i)); 
    pulse(2*i) = max(theta(:,i));
end
t_axis = t_axis(1:length(pulse)); 

% pulse colors
theta_pulse_colors     = colors(pulsed_neurons, :);
greyscale_pulse_colors = zeros(2 * no_pulses, 3);
greyscale_pulse_colors(1:2:end, :) = colors(pulsed_neurons, :);
greyscale_pulse_colors(2:2:end, :) = colors(pulsed_neurons, :);

pulse_lines_greyscale   = unique(100 * t_axis(2:end-1)); 
pulse_lines_ratecurves  = unique(t_axis(2:end-1));

%% generate data
W_cell = cell(1, numel(eps_cell));
data_struct = cell(1, numel(eps_cell)); 
global_maxval = 0;

for s = 1:numel(eps_cell)
    % matrices and global limits for colormap
    W_cell{s} = graph2net(sA, eps_cell{s}, delta_cell{s});
    current_maxval = max(abs(W_cell{s}(:) + 1));
    if current_maxval > global_maxval
        global_maxval = current_maxval;
    end

    % get solution to ode
    soln = sA2soln(sA,T,X0,eps_cell{s},delta_cell{s},theta);

    % fps
    print_flag = 1;
    FPstruct = W2FP(W_cell{s},b,print_flag);

    T_projections = 500;
    num_attractors = size(FPstruct.corefixpts, 1);
    all_activity = [];
    solns = cell(num_attractors, 1);

    for i = 1:num_attractors
        init_perturb = [0.0161, 0.0758, 0.0871, 0.0351, 0.0686, 0.0294];
        X0_proj = FPstruct.corefixpts(i, :) + init_perturb;
        soln_proj = threshlin_ode(W_cell{s}, b, T_projections, X0_proj);
        solns{i} = soln_proj;
        keep_idx = round(0.4 * size(soln_proj.X, 1)):size(soln_proj.X, 1);
        all_activity = [all_activity; soln_proj.X(keep_idx, :)];
    end

    % PCA
    [coeff, ~, ~] = pca(all_activity);

    % project into the first 3 components
    proj_mat = coeff(:, 1:3);
    %proj_mat = rand(n, 3); % for a random projection
    
    % save results
    data_struct{s}.soln = soln;
    data_struct{s}.num_attractors = num_attractors;
    data_struct{s}.solns = solns;
    data_struct{s}.proj_mat = proj_mat;

end


%% plotting loop

close all
ds_factor = 10; % downsampling factor for PCA trajectory points

beginning_of_pulse_values = zeros(no_pulses, n);
end_of_pulse_values = zeros(no_pulses, n);

for s=1:numel(eps_cell)
    % unpack data
    W = W_cell{s};
    soln = data_struct{s}.soln;
    num_attractors = data_struct{s}.num_attractors;
    solns = data_struct{s}.solns;
    proj_mat = data_struct{s}.proj_mat;

    figure();
    t_layout = tiledlayout(9, 10, 'TileSpacing', 'compact', 'Padding', 'compact');

    % plot matrix
    ax1 = nexttile(1, [4, 2]);
    imagesc(W)
    axis square
    colormap(ax1, redblue_brewer());
    clim(ax1, [-1 - global_maxval, -1 + global_maxval]);
    xticks(1:n); yticks(1:n)
    cb = colorbar(ax1);
    tickvals = unique([-1 + eps_cell{s}(:); -1 - delta_cell{s}(:)]);
    cb.Ticks = tickvals;
    cb.TickLabels = arrayfun(@(x) sprintf('%.2f', x), tickvals, 'UniformOutput', false);
    title(sprintf('W (%s)', labels{s}))

    % plot greyscale
    ax_gray = nexttile(3, [4, 8]);
    plot_grayscale(soln.X);

    g_cmap = ones(951,1) - [.05:.001:1]';
    g_cmap = [1 1 1; g_cmap * [1 1 1]];
    colormap(ax_gray, g_cmap);
    colormap(ax1, redblue_brewer()); % restore matrix colormap

    hold on
    for i = 1:2*no_pulses %two lines per pulse: beginning and end
        xline(pulse_lines_greyscale(i),'Color',greyscale_pulse_colors(i,:),'LineWidth',1,'Alpha',1) %plot red line on greyscale where there is a pulse
    end
    hold off
    yticks(1:n)
    yticklabels(neuron_labels);

    % plot pulses
    nexttile(43, [1, 8])
    plot(t_axis,pulse,'-k');
    title(['theta pulses with width = ',num2str(p),', height = ', num2str(a)])
    xlim([0,max(t_axis)])
    ylim([min(pulse)-0.1,max(pulse)+0.1]);
    v = [t_axis',pulse'];
    v = v(2:length(t_axis)-1,:);
    f = 1:4*no_pulses;
    f = reshape(f,4,no_pulses)';
    patch('Faces',f,'Vertices',v,'FaceVertexCData',theta_pulse_colors,'FaceColor','flat')

    % plot rate curves
    nexttile(53, [4, 8])
    plot_ratecurves(soln.X,soln.time,colors);
    hold on
    for i = 1:no_pulses %plot only beggining of pulse
        xline(pulse_lines_ratecurves(2*i-1),'Color',greyscale_pulse_colors(2*i-1,:),'LineWidth',1,'Alpha',1,'LineStyle',':') %plot red line on ratecurves where there is a pulse
        xline(pulse_lines_ratecurves(2*i),'Color',greyscale_pulse_colors(2*i,:),'LineWidth',1,'Alpha',1,'LineStyle',':') %plot red line on ratecurves where there is a pulse
        antagonist = rem(pulsed_neurons(i)+3,6); %opposite neuron is three neurons more mod 6
        if antagonist == 0 % 6 mod 6 is 0, so must change it to 6
            antagonist = 6;
        end
        %save end and beggining of pulse values:
        [~,soln_idx] = min(abs(soln.time-pulse_lines_ratecurves(2*i-1))); %convert to soln.X index
        beginning_of_pulse_values(i,:) = soln.X(soln_idx,:);
        %
        [~,soln_idx] = min(abs(soln.time-pulse_lines_ratecurves(2*i))); %convert to soln.X index
        end_of_pulse_values(i,:) = soln.X(soln_idx,:);
    end
    hold off
    xlim([0,max(t_axis)])
    legend(neuron_labels, 'Location', 'northeast');

    nexttile(51, [4, 2])
    hold on
    ds_factor = 10; %downsample because it's way too many pts
    for i = 1:num_attractors
        % project the full trajectory
        proj = solns{i}.X * proj_mat;
        X = solns{i}.X;

        % keep only the stable part (steady state)
        steady_idx = round(size(proj, 1) / 2):size(proj, 1);

        % downsample for plotting
        p_ds = downsample(proj(steady_idx, :), ds_factor);
        x_ds = downsample(X(steady_idx, :), ds_factor);

        % color the trajectory by highest firing node at each point:
        % find most active neuron at each downsampled step
        [~, leading_neuron] = max(x_ds, [], 2);

        for ts = 1:(size(p_ds, 1) - 1)
            line(p_ds(ts:ts+1, 1), p_ds(ts:ts+1, 2), p_ds(ts:ts+1, 3), ...
                'Color', colors(leading_neuron(ts), :), 'LineWidth', 2);
        end

        xlabel('PC 1'); ylabel('PC 2'); zlabel('PC 3');
        title('PCA');
        grid on; view(3);
        axis tight
    end
end

fprintf('\nseed used for this run: %u\n', my_seed);


