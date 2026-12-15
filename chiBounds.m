function bounds = chiBounds(degrees ,alpha)
    bounds = chi2inv([ alpha /2,1- alpha /2], degrees);
end
