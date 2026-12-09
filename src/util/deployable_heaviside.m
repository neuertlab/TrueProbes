function x = deployable_heaviside(x)
x(x>=0) = 1;
x(x<0) = 0;
end