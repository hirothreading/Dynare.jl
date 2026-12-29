function corrected_derivs(on)
% Makes MATLAB run a copy of +identification/get_perturbation_params_derivs.m (../_common/use_replaced_dynare72.m) with one correction, or with on = false the stock file.
% The permutation matrix P_uu_u adds to the column (u1, u2, u3) of kron(zuup, zup) the one with the two future shocks u2 and u3 exchanged, as P_xu_u does for the
% states: [1,3,2,4], not the cyclic [1,3,4,2]. It only enters dghuss (README.md). Hand-written; no expected value is typed in here.
relfile = '+identification/get_perturbation_params_derivs.m';
if on
    use_replaced_dynare72(relfile, {'P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,4,2]));', ...
                                    'P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,2,4]));'});
else
    use_replaced_dynare72(relfile, {});
end
end
