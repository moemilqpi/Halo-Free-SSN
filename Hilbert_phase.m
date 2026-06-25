function phs_new = Hilbert_phase(phs,u,v,Lc,theta)
    [Nx,Ny] = size(phs);
    FT_phs = fftshift(fft2(phs));
    num_theta = length(theta);
    array_phs = zeros(Nx,Ny,num_theta+1);
    array_phs(:,:,1) = phs;
    for i=1:num_theta
        array_phs(:,:,i+1) = imag(ifft2(ifftshift(FT_phs.*Hb_filter(u,v,Lc,theta(i)))));
    end
    phs_new = max(array_phs,[],3);
end