function [model_str, coeffs, R2] = fit_2D_surface(x, y, z, var1, var2)
  % Design matrix up to quadratic terms
  Xmat = [ones(size(x)), x, y, x.^2, x.*y, y.^2];
  coeffs = Xmat \ z;

  % Predictions
  zhat = Xmat * coeffs;

  % R²
  ss_res = sum((z - zhat).^2);
  ss_tot = sum((z - mean(z)).^2);
  R2 = 1 - ss_res/ss_tot;

  % Readable string (12 decimals, decimal format)
  model_str = sprintf("%.60f + %.60f * strain_%s_bits + %.60f * strain_%s_bits + %.60f * pow((strain_%s_bits), 2) + %.60f * strain_%s_bits * strain_%s_bits + %.60f * pow((strain_%s_bits), 2)", ...
  coeffs(1), coeffs(2), var1, coeffs(3), var2, ...
  coeffs(4), var1, coeffs(5), var1, var2, coeffs(6), var2);
end

