function tf = is_nondegenerate(W,b)
% function tf = is_nondegenerate(W,b) checks if the TLN (W,b) is
% nondegenerate or not. A TLN (W,b) is nondegenerate if b_i>0 for at least
% one i, det(I-W_sigma) /neq 0 for every sigma, for any sigma sich that
% b_i>0 for all i in sigma we have det((I-W_sigma)_i,b_sigma) /neq 0.
tf = 1;

n = size(W,1);

if ~any(b>0)
    tf = 0;
    disp('degenerate: not one positive b_i')
    return
end

%indices for which b_i>0
I = find(b>0);
m = length(I);

%for all subsets such that b_i>0:
for k=1:m
    sets=nchoosek(I,k);
    for j=1:size(sets,1) %for each of these sets
        sig = sets(j,:);
        A = eye(size(sig,2)) - W(sig,sig);
        for i = 1:size(sig,2)
            B = A;
            B(:,i) = b(sig);
            if det(B) == 0
                tf = 0;
                disp('degenerate: a Cramer det is 0 !!!')
                return
            end
        end
    end
end

for k=1:n
    sets=nchoosek(1:n,k); % create all the subsets of 1..n of size k
    for i=1:size(sets,1) %for each of these sets
        sig = sets(i,:);
        if det(eye(size(sig,2)) - W(sig,sig)) == 0
            tf = 0;
            disp('degenerate: some det(I-W_sigma) = 0 !!!')
            return
        end
    end
end

disp('**nondegenerate :)**')

end


