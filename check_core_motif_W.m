function [TF_min_perm, TF_perm] = check_core_motif_W(W,b)

% function [TF_minperm, TF_perm] = check_core_motif(sA,e,d,theta)
%
% determines whether the CTLN model network with graph adj mtx sA is a core
% motif (i.e. the full support is the unique fixed point of the CTLN defined by the graph).
%
% TF_min _perm is true if the full support is the unique fixed point
%
% TF_perm is true if the full support is a fixed point
%
% this is a wrapper for "check_fixedpt"; also calls num2sigma.m and graph2net.m
%
% created May 28, 2018

n = size(W,1);

if nargin<2 || isempty(b)
    b = ones(n,1);
end;

%...................................
TF_min_perm=0;
TF_perm=0;

sig = num2sigma(2^n-1,n);  % This should correspond to full support

TF_perm = check_fixedpt(W,sig,b);

if TF_perm==1
    i=1;
    sub_fp=0;  % this is a boolean that becomes 1 if we ever find a subnetwork that
    % supports a fixed point
    while (i<= 2^n-2) && (sub_fp == 0)  % note that the full support happens at 2^n-1
        sig = num2sigma(i,n);
        sub_fp = check_fixedpt(W,sig,b);
        i=i+1;
    end
    if sub_fp == 0
        TF_min_perm=1;
    end
end



