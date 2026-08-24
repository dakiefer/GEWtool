function [m1, m2] =  matchModesAtConstW(dat1,dat2)
% matchModesAtConstW - best match between modes of two datasets
% 
% Returns indices m1(i) and m2(i) such that 
% dat1.k(m1,i) is closest to dat2.k(m2,i).
% 
% 2026 - Daniel A. Kiefer, Institut Langevin, CNRS, France

m1 = cell(1,dat1.Nw);
m2 = cell(1,dat1.Nw);

for i = 1:dat1.Nw
    k1 = dat1.k(:,i)*dat1.gew.np.h0; 
    k2 = dat2.k(:,i)*dat2.gew.np.h0;
    dk = k2.' - k1;
    C = abs(dk);            % equal weigths for real and imaginary parts
    M = matchpairs(C, 0.1); % M(:,1) -> Index in k1, M(:,2) -> in k2
    m1{i} = M(:,1); % index for dat1
    m2{i} = M(:,2); % index for dat2
end
