function [coeffs, best_order, best_R2] = fit_poly_delta(X, Y)
  best_R2 = -Inf;
  best_order = 1;
  coeffs = [];

  for order = 1:3
    p = polyfit(X, Y, order);
    yhat = polyval(p, X);
    SSres = sum((Y - yhat).^2);
    SStot = sum((Y - mean(Y)).^2);

    if SStot == 0
      R2 = 1;
    else
      R2 = 1 - SSres / SStot;
    end

    if R2 > best_R2
      best_R2 = R2;
      best_order = order;
      coeffs = p;
      if R2 >= 0.999
        break;
      end
    end
  end
end
