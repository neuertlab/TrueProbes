function Q = cdf_from_atoms(SI, atoms, probs)
% CDF from atoms (no heaviside matrices)
if isempty(atoms)
    Q = zeros(size(SI));
    return;
end
atoms = atoms(:);
probs = probs(:);
[atoms, order] = sort(atoms);
probs = probs(order);
cum = [0; cumsum(probs)];
edges = [-inf; atoms; inf];
bin = discretize(SI, edges);
Q = reshape(cum(bin),1,[]);
end