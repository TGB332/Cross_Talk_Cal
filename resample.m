function resampled_data = resample(y, n_new)
  y = y(:);                  % Ensure column vector
  n_old = length(y);

  x_old = linspace(0,1,n_old);
  x_new = linspace(0,1,n_new);

  resampled_data = interp1(x_old, y, x_new, 'linear');
  resampled_data = resampled_data(:);
end

