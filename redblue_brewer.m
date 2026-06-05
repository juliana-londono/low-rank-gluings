function cmap = redblue_brewer()
% ColorBrewer 'RdBu' diverging colormap (256 colors), white at center
cmap = [...
    5,48,97;
    33,102,172;
    67,147,195;
    146,197,222;
    209,229,240;
    247,247,247;
    253,219,199;
    244,165,130;
    214,96,77;
    178,24,43;
    103,0,31] / 255;

% interpolate to 256
cmap = interp1(linspace(0,1,size(cmap,1)), cmap, linspace(0,1,256), 'linear');
end
