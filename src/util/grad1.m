function g = grad1(q, grid)
% Safe 1D gradient w.r.t. a grid (handles row/col vectors)
qcol = q(:);
gcol = gradient(qcol, grid(:));
g = reshape(gcol, size(q)); % preserve q's shape
end