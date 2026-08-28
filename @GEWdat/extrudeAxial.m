function fe = extrudeAxial(mode, field, x)
    if ~isvector(x); error('GEWtool:extrudeAxial','x points should be a vector.'); end
    if ~iscolumn(x), x = x.'; end
    x = shiftdim(x,-1);
    if ~iscell(field), field = {field}; end
    if size(field{1},1) == 1 && size(field{1},2) == 1 % data needs to be squeezed
        for i = 1:length(field)
            field{i} = squeeze(field{i}); 
        end
    end
    fe = cell(size(field));
    for i = 1:length(field)
        fi = field{i}; % field of size 1 x 1 x Nypoints x udof x ... 
        nd = ndims(fi); 
        perm = [1, nd+1, 2:nd]; 
        fiExtruded = permute(fi,perm); % add dimension at fourth position
        fe{i} = fiExtruded.*exp(1i*mode.k.*x); 
    end
    if isscalar(fe)
        fe = fe{1}; 
    end
end
