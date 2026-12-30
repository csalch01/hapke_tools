function w = invert(r_h, max_iter, b, c, inc, phi, S_0)

    w = zeros(size(r_h));
    target = r_h;
    
    w_guess = 0.5 * ones(size(target));
    w_prev  = 0.4 * ones(size(target));
    
    fprintf('Begin\n');
    
    for iter = 1:max_iter
        r_calc = zeros(size(target));
        for i = 1:numel(target)
            r_calc(i) = hem_hap(b, c, inc, phi, w_guess(i), S_0(i));
        end
        
        error = r_calc - target;
        
        if max(abs(error)) < 1e-9
            fprintf('Converged');
            break;
        end
        
        r_prev = zeros(size(target));
        for i = 1:numel(target)
            r_prev(i) = hem_hap(b, c, inc, phi, w_prev(i), S_0(i));
        end
        error_prev = r_prev - target;
        
        delta_w = w_guess - w_prev;
        delta_r = error - error_prev;
        
        delta_r(delta_r == 0) = 1e-10; 
        
        w_new = w_guess - error .* (delta_w ./ delta_r);
        
        w_new = max(0, min(1, w_new));
        
        w_prev = w_guess;
        w_guess = w_new;
        
        fprintf('%d) max error %.9f\n', iter, max(abs(error)));
    end
    
    w_guess(w_guess < 0) = 0;
    w = w_guess;
end

function A = hem_hap(b, c, inc, phi, w, S_0)
    mu_e = linspace(0.01, 0.99, 100);
    phi_vec = linspace(0, 180, 180);
    e = acosd(mu_e);

    [E_grid, Phi_grid] = meshgrid(e, phi_vec);
    [Mu_e_grid, ~] = meshgrid(mu_e, phi_vec);

    r_hap = hapke(b, c, inc, E_grid, Phi_grid, phi, w, S_0);

    int_mu = trapz(mu_e, r_hap .* Mu_e_grid, 2); 
    A = trapz(phi_vec * (pi/180), int_mu) / pi; 
end

function r = hapke(b, c, inc, e, psi, phi, w, S_0)
    mu_g = cosd(inc).*cosd(e) + sind(inc).*sind(e).*cosd(psi);
    mu_g = max(-1, min(1, mu_g));
    g = acosd(mu_g);

    h = 0.109;
    p = 1 + b.*mu_g + c.*(3.*mu_g.^2 - 1)./2;
    p_0 = 1 + b + c;

    B_0 = S_0 ./ (p_0 .* w);
    B_0(w == 0) = 0;
    B = B_0 ./ (1 + 1 / h * tand(g / 2));

    K = -log(1 - 1.209.*phi.^(2/3)) ./ (1.209.*phi.^(2/3));
    r_0 = (1 - sqrt(1 - w)) ./ (1 + sqrt(1 - w));

    mu_i = cosd(inc);
    mu_e = cosd(e);
    muKi = mu_i ./ K;
    muKe = mu_e ./ K;

    H_i = 1 ./ (1 - w.*muKi .* ((r_0 + (1 - 2.*r_0.*muKi)./2) .* log((1 + muKi)./muKi)));
    H_e = 1 ./ (1 - w.*muKe .* ((r_0 + (1 - 2.*r_0.*muKe)./2) .* log((1 + muKe)./muKe)));
    
    H_i(w == 0) = 0;
    H_e(w == 0) = 0;

    r = K.*w./4 .* 1./(mu_i + mu_e) .* (p.*(1+B) + (H_i.*H_e - 1));
end