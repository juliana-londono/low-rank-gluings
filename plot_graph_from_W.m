function plot_graph_from_W(W,colors,middleflag)

n=size(W,1);

if nargin<2 || isempty(colors)
        colors = lines(n);
end;

if nargin<3 || isempty(middleflag)
    middleflag = 0;
end;

% determine positions for nodes
r=1;
if middleflag
    idxs = 1:n-1;
    x=r*cos(-(idxs-1)*2*pi/(n-1) + pi/2);
    y=r*sin(-(idxs-1)*2*pi/(n-1) + pi/2);
    x = [x 0]; y = [y 0]; % add last node in center
else
    idxs=1:n;
    x=r*cos(-(idxs-1)*2*pi/n + pi/2);
    y=r*sin(-(idxs-1)*2*pi/n + pi/2);
end;

% plot arrows
for j=1:n
    for i=1:n
        if W(i,j) > -1
            dir=[x(i), y(i)]-[x(j),y(j)];
            quiver(x(j), y(j), dir(1), dir(2),.87,'-k','LineWidth',1.5, 'MaxHeadSize', .6);  % Adjust this line to affect arrowheads and edge length
            hold on;
        end
    end
end

% plot nodes
for i=1:n
    plot(x(i),y(i),'.','color',colors(i,:),'Markersize',30)
        text(x(i), y(i), sprintf('%d', i), ...
         'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'middle', ...
         'FontSize', 12, 'Color', 'w', 'FontWeight', 'bold')
    hold on;
end

% touch ups
xlim([-1.2*r, 1.3*r]);
ylim([-1.2*r, 1.3*r]);
set(gca,'XTick',[]); % to remove tick marks on x-axis
set(gca,'YTick',[]); % to remove tick marks on y-axis
hold off;
end