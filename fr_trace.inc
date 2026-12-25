            ! ---- fr_trace.inc -------------------------------------------------
            ! trace of cell ic_ at the face point (fam_, ifp_, jfp_, kfp_):
            !   Qf_   : solution extrapolated to the face point
            !   gf_   : gradient at the SPs (nablaQs) extrapolated to the face point
            !   uf_   : prescribed velocity,  etaf_ : resistivity at the face point
            !   nrm_  : face metric |J| grad(xi_fam),  sgn_ = -1 on a "lower" face
            ! (kept inline so that no module array is touched inside an
            !  OpenACC "routine seq" procedure)
            Qf_(:) = 0d0
            gf_(:, :) = 0d0
            do sp_ = 1, N
                is_ = ifp_; js_ = jfp_; ks_ = kfp_
                if (fam_ == 1) then
                    is_ = sp_; w_ = Lmat(ifp_, sp_)
                else if (fam_ == 2) then
                    js_ = sp_; w_ = Lmat(jfp_, sp_)
                else
                    ks_ = sp_; w_ = Lmat(kfp_, sp_)
                end if
                Qf_(:) = Qf_(:) + w_*Q(:, is_, js_, ks_, ic_)
                gf_(:, 1) = gf_(:, 1) + w_*nablaQs(:, 1, is_, js_, ks_, ic_)
                gf_(:, 2) = gf_(:, 2) + w_*nablaQs(:, 2, is_, js_, ks_, ic_)
                gf_(:, 3) = gf_(:, 3) + w_*nablaQs(:, 3, is_, js_, ks_, ic_)
            end do
            sgn_ = 1
            if (fam_ == 1) then
                uf_(:) = preUifp(:, ifp_, jfp_, kfp_, ic_)
                etaf_ = etaifp(ifp_, jfp_, kfp_, ic_)
                nrm_(:) = S1(1, :, ifp_, jfp_, kfp_, ic_)
                if (ifp_ == 1) sgn_ = -1
            else if (fam_ == 2) then
                uf_(:) = preUjfp(:, ifp_, jfp_, kfp_, ic_)
                etaf_ = etajfp(ifp_, jfp_, kfp_, ic_)
                nrm_(:) = S2(2, :, ifp_, jfp_, kfp_, ic_)
                if (jfp_ == 1) sgn_ = -1
            else
                uf_(:) = preUkfp(:, ifp_, jfp_, kfp_, ic_)
                etaf_ = etakfp(ifp_, jfp_, kfp_, ic_)
                nrm_(:) = S3(3, :, ifp_, jfp_, kfp_, ic_)
                if (kfp_ == 1) sgn_ = -1
            end if
            ! -------------------------------------------------------------------
