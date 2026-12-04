function Z = eval_2D_surface(coeffs, x, y)
  Z = coeffs(1) + coeffs(2)*x + coeffs(3)*y + ...
      coeffs(4)*x.^2 + coeffs(5)*x.*y + coeffs(6)*y.^2;
end
