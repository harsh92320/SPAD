classdef MaterialGrid
    properties (SetAccess = private)
        eps    (:,1) double = zeros(0,1)
        ni     (:,1) double = zeros(0,1)
        Eg     (:,1) double = zeros(0,1)
        Eth    (:,1) double = zeros(0,1)
        mu_n   (:,1) double = zeros(0,1)
        mu_p   (:,1) double = zeros(0,1)
        vsat_n (:,1) double = zeros(0,1)
        vsat_p (:,1) double = zeros(0,1)
        mc     (:,1) double = zeros(0,1)
        mh     (:,1) double = zeros(0,1)
        E_ie   (:,1) double = zeros(0,1)
        E_ih   (:,1) double = zeros(0,1)
        tau_n  (:,1) double = zeros(0,1)
        tau_p  (:,1) double = zeros(0,1)
        Nc     (:,1) double = zeros(0,1)
        Nv     (:,1) double = zeros(0,1)
        mat_name (:,1) string = strings(0,1)
    end

    methods
        function obj = MaterialGrid(prop)
            arguments
                prop.eps    (:,1) double = zeros(0,1)
                prop.ni     (:,1) double = zeros(0,1)
                prop.Eg     (:,1) double = zeros(0,1)
                prop.Eth    (:,1) double = zeros(0,1)
                prop.mu_n   (:,1) double = zeros(0,1)
                prop.mu_p   (:,1) double = zeros(0,1)
                prop.vsat_n (:,1) double = zeros(0,1)
                prop.vsat_p (:,1) double = zeros(0,1)
                prop.mc     (:,1) double = zeros(0,1)
                prop.mh     (:,1) double = zeros(0,1)
                prop.E_ie   (:,1) double = zeros(0,1)
                prop.E_ih   (:,1) double = zeros(0,1)
                prop.tau_n  (:,1) double = zeros(0,1)
                prop.tau_p  (:,1) double = zeros(0,1)
                prop.Nc     (:,1) double = zeros(0,1)
                prop.Nv     (:,1) double = zeros(0,1)
                prop.mat_name (:,1) string = strings(0,1)
            end
            obj.eps    = prop.eps;
            obj.ni     = prop.ni;
            obj.Eg     = prop.Eg;
            obj.Eth    = prop.Eth;
            obj.mu_n   = prop.mu_n;
            obj.mu_p   = prop.mu_p;
            obj.vsat_n = prop.vsat_n;
            obj.vsat_p = prop.vsat_p;
            obj.mc     = prop.mc;
            obj.mh     = prop.mh;
            obj.E_ie   = prop.E_ie;
            obj.E_ih   = prop.E_ih;
            obj.tau_n  = prop.tau_n;
            obj.tau_p  = prop.tau_p;
            obj.Nc     = prop.Nc;
            obj.Nv     = prop.Nv;
            obj.mat_name = prop.mat_name;
        end
    end

    methods (Static)
        function obj = build(layers, materials, grid)
            arguments
                layers   (:,1) core.Layer
                materials containers.Map
                grid     core.Grid1D
            end

            nn = grid.no_of_nodes;
            eps_    = zeros(nn, 1);
            ni_     = zeros(nn, 1);
            Eg_     = zeros(nn, 1);
            Eth_    = zeros(nn, 1);
            mu_n_   = zeros(nn, 1);
            mu_p_   = zeros(nn, 1);
            vsat_n_ = zeros(nn, 1);
            vsat_p_ = zeros(nn, 1);
            mc_     = zeros(nn, 1);
            mh_     = zeros(nn, 1);
            E_ie_   = zeros(nn, 1);
            E_ih_   = zeros(nn, 1);
            tau_n_  = zeros(nn, 1);
            tau_p_  = zeros(nn, 1);
            Nc_     = zeros(nn, 1);
            Nv_     = zeros(nn, 1);
            mat_name_ = strings(nn, 1);

            x_start = 0.0;
            x = grid.x;

            for i = 1:length(layers)
                lyr = layers(i);
                x_end = x_start + lyr.thickness;
                mat = materials(lyr.material);

                mask = (x >= x_start - 1e-16) & (x <= x_end + 1e-16);
                if ~any(mask)
                    x_start = x_end;
                    continue;
                end

                mat_name_(mask) = lyr.material;
                eps_(mask)    = mat.eps_r * core.Constants.EPS0;
                ni_(mask)     = mat.ni();
                Eg_(mask)     = mat.Eg();
                Eth_(mask)    = mat.Eg() * 1.5 * core.Constants.Q;
                mu_n_(mask)   = mat.mu_n;
                mu_p_(mask)   = mat.mu_p;
                vsat_n_(mask) = mat.vsat_n;
                vsat_p_(mask) = mat.vsat_p;
                mc_(mask)     = mat.mc;
                mh_(mask)     = mat.mh;
                E_ie_(mask)   = mat.E_ie;
                E_ih_(mask)   = mat.E_ih;
                tau_n_(mask)  = mat.tau_n;
                tau_p_(mask)  = mat.tau_p;
                Nc_(mask)     = mat.Nc();
                Nv_(mask)     = mat.Nv();

                x_start = x_end;
            end

            obj = core.MaterialGrid(eps=eps_, ni=ni_, Eg=Eg_, Eth=Eth_, ...
                mu_n=mu_n_, mu_p=mu_p_, vsat_n=vsat_n_, vsat_p=vsat_p_, ...
                mc=mc_, mh=mh_, E_ie=E_ie_, E_ih=E_ih_, ...
                tau_n=tau_n_, tau_p=tau_p_, Nc=Nc_, Nv=Nv_, ...
                mat_name=mat_name_);
        end
    end
end
