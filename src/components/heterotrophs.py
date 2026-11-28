import warnings

import numpy as np

from ..core.base import BaseOrg, Elms
from ..utils import functions as fns


class Heterotrophs(BaseOrg):
    def __init__(self,
                 name,
                 g_max=2.4,  # [d-1] Maximum ingestion rate (Kerimoglu22: 2.4 Cil to 4.0 BacF/HF)
                 K_i=10.,  # [mmolC m-3] Half-saturation cst for ingestion (Kerimoglu22: 10 bacteria, 20 grazers)
                 eff_C=0.6,  # [-] C assimilation efficiency
                 eff_N=1.,  # [-] N assimilation efficiency
                 eff_P=1.,  # [-] P assimilation efficiency
                 zeta_resp=0.05,  # [d-1] Basal respiration rate
                 lysrate_lin=0.1,  # [d-1] Linear lysis rate
                 lysrate_quad=0.,  # [m3 mmolC-1 d-1] Quadratic lysis rate
                 mortrate_lin=0.,  # [d-1] Linear mortality rate
                 mortrate_quad=0.,  # [m3 mmolC-1 d-1] Quadratic mortality rate
                 f_unass_excr=0.8,  # [-] Organic fraction of unassimilated excretes
                 f_unass_Si=0.9,  # [-] Detrital fraction of unassimilated silicate
                 A_E=0.65,  # [-] Activation energy for T scaling (Kerimoglu22)
                 T_ref=283.15,  # [K] Reference temperature (Kerimoglu22)
                 eps_kd=0.012,  # [m2 mmolC-1] Specific attenuation coefficient (Kerimoglu22)
                 K_NH4_uptake=0.5,  # [mmolN m-3] Half-saturation cst for NH4 uptake (with coupled_nutrients; = phyto KNH4)
                 K_DIP_uptake=0.05,  # [mmolP m-3] Half-saturation cst for DIP uptake (with coupled_nutrients; = phyto KDIP)
                 prescribe_aggregate_from_setup=False,  # Whether to use prescribed aggregate from Setup
                 prescribed_resusp_ewma_alpha=0.0,  # EWMA smoothing for prescribed aggregate coupling
                 prescribed_organomin_coupling_fraction=1.0,  # Organo-mineral coupling fraction for prescribed aggregate
                 dt2=False,
                 dtype=np.float64,
                 bound_temp_to_1=True,  # Whether to bound temperature limitation to [0,1]
                 **kwargs,
                 ):

        super().__init__(dtype=dtype)

        self.source_ing_P_unassimilated_to_dim = None
        self.source_ing_N_unassimilated_to_dim = None
        self.source_ing_C_unassimilated_to_dim = None
        self.source_ing_P_unassimilated_to_dom = None
        self.source_ing_N_unassimilated_to_dom = None
        self.source_ing_P_unassimilated = None
        self.source_ing_C_unassimilated_to_dom = None
        self.source_ing_N_unassimilated = None
        self.source_ing_C_unassimilated = None
        self.source_ing_N_assimilated = None
        self.source_ing_P_assimilated = None
        self.source_ing_C_assimilated = None
        self.ing_P = None
        self.ing_N = None
        self.ing_C = None
        self.lim_T = None
        self.coupled_consumers = None
        self.coupled_targets = None
        self.classname = 'Het'  # Name used as prefix for variables (used in Model.finalizeres vs varinfos)
        self.name = name
        self.g_max = g_max
        self.K_i = K_i
        self.eff_C = eff_C
        self.eff_N = eff_N
        self.eff_P = eff_P
        self.zeta_resp = zeta_resp
        self.lysrate_lin = lysrate_lin
        self.lysrate_quad = lysrate_quad
        self.mortrate_lin = mortrate_lin
        self.mortrate_quad = mortrate_quad
        self.f_unass_excr = f_unass_excr
        self.f_unass_Si = f_unass_Si
        self.A_E = A_E
        self.T_ref = T_ref
        self.eps_kd = eps_kd
        self.K_NH4_uptake = K_NH4_uptake
        self.K_DIP_uptake = K_DIP_uptake
        self.prescribe_aggregate_from_setup = prescribe_aggregate_from_setup
        self.prescribed_resusp_ewma_alpha = prescribed_resusp_ewma_alpha
        self.prescribed_organomin_coupling_fraction = prescribed_organomin_coupling_fraction

        self.pref = {}
        for k, v in kwargs.items():
            if k.startswith('pref'):
                self.pref[k.split("_", maxsplit=1)[1]] = v

        # Per-prey ingestion mirror (see set_coupling): [(target_index, prey_name)] to export,
        # empty unless the matching 'ing_<prey>_C' diagnostics are requested. Empty -> the
        # mirror loop in get_source_ingestion is a no-op (free during optimisation).
        self._ingestion_mirror = []

        self.dt2 = dt2
        self.bound_temp_to_1 = bound_temp_to_1

        # Source and sink terms
        self.source_ingestion = Elms(dict=True)
        self.sink_ingestion = Elms()
        self.sink_respiration = Elms()
        self.sink_lysis = Elms()
        self.sink_mortality = Elms()
        self.sink_vertical_loss = Elms()  # Vertical loss coupled to mineral flocs
        # No remineralization closure in the water column; with coupled_remin_products, the biomass held in
        # the bed is mineralized there (BaseOrg._exchange_with_bed, at one rate: _bed_remineralization_rates)
        self.sink_remineralization = Elms()
        self.sink_remineralization.C = self.sink_remineralization.N = self.sink_remineralization.P = 0.
        self.sink_remineralization.Si = 0.
        self.coupled_remin_products = None
        # Uptake of NH4 and DIP filling the stoichiometric deficit of growth, with coupled_nutrients (NH4, DIP)
        self.source_uptake = Elms()
        self.source_uptake.NH4 = self.source_uptake.N = self.source_uptake.P = 0.
        self.coupled_nutrients = None

        # Coupling links
        self.coupled_aggregate = None  # Link to Macroflocs for vertical dynamics

    def _max_uptake(self, pool_name, growth_C):
        """Maximal uptake [mmol m-3 d-1] of NH4 or DIP (coupled_nutrients): the N or P deficit of the C-permitted
        growth, times a Monod limitation by the nutrient. 0 without the coupling, or when the food covers it."""
        if self.coupled_nutrients is None or pool_name not in self.coupled_nutrients:
            return 0.
        if pool_name == 'NH4':
            deficit, K = self.QN * growth_C - self.eff_N * self.ing_N, self.K_NH4_uptake
        else:
            deficit, K = self.QP * growth_C - self.eff_P * self.ing_P, self.K_DIP_uptake
        c = max(0., self.coupled_nutrients[pool_name].concentration)
        return max(0., deficit) * c / (c + K)

    def _bed_remineralization_rates(self):
        """Constant QN and QP: the biomass held in the bed is mineralized at ONE rate for C, N and P, the N rate
        of the closure (as the C of the other bed matter). Per-currency rates would return the eroded biomass
        with another composition and make the water-column quotas drift (QP -> 0 at the DIP rate)."""
        rates = self._remineralization_rates()
        return {cur: rates['N'] for cur in ('C', 'N', 'P')} if 'N' in rates else {}

    def set_coupling(self, coupled_targets,
                     coupled_consumers=None,
                     coupled_aggregate=None,
                     coupled_remin_products=None,
                     coupled_nutrients=None):
        # Coupling links
        self.coupled_targets = coupled_targets  # preys (for zooplankton), but can also be OM
        self.coupled_consumers = coupled_consumers
        self.coupled_remin_products = coupled_remin_products  # bed only (see __init__)
        # NH4 and/or DIP -> nutrient uptake (see get_sources), by pool name
        self.coupled_nutrients = {c.name: c for c in coupled_nutrients} if coupled_nutrients else None

        self._attach_aggregate(coupled_aggregate)

        for t in self.coupled_targets:
            if t.name not in self.pref.keys():
                self.pref[t.name] = 0.
        # Tolerance rather than an exact float comparison: preferences given as thirds
        # never sum to exactly 1. Warn only -- this used to block on input(), which hangs
        # a parallel optimisation or a batch job in the middle of Model.__init__.
        pref_sum = sum(self.pref.values())
        if abs(pref_sum - 1.0) > 1e-9:
            warnings.warn(f"{self.name}: prey preferences sum to {pref_sum} instead of 1.",
                          RuntimeWarning, stacklevel=2)

        # Optimization: Pre-compute temperature limitation array for entire simulation
        if self.setup is not None:
            self._precompute_temp_limitation(
                A_E=self.A_E, T_ref=self.T_ref, boltz=True,
                bound_temp_to_1=self.bound_temp_to_1, suffix=''
            )

        # Diagnostic mirror of the per-prey ingestion. source_ingestion.C[prey] is a dict and
        # cannot be exported as a diagnostic column; this flattens the entries the caller asked
        # for into scalar 'ing_<prey>_C' attributes (mass-neutral, pure output). GATED on the
        # requested diagnostics AND on preference>0, so it is empty during optimisation (no
        # diagnostics) and the hot-loop update in get_source_ingestion costs nothing there.
        # The exact grazing split (prey -> consumers) it enables replaces the static-preference
        # approximation in flux_network. N/P/Si follow as prey_sink_ingestion.<cur> x C-share.
        diags = self.diagnostics or []
        self._ingestion_mirror = [(i, t.name) for i, t in enumerate(self.coupled_targets)
                                  if self.pref.get(t.name, 0.0) > 0 and f'ing_{t.name}_C' in diags]
        for _, name in self._ingestion_mirror:
            setattr(self, f'ing_{name}_C', np.nan)  # must exist before the first diagnostic read

    def get_sources(self, t=None, t_idx=None):
        # Optimization: Use pre-computed temperature limitation
        self.lim_T = self.limT_array[t_idx]

        # SOURCES
        self.get_source_ingestion()

        # SINKS
        self.get_sink_mortality()
        self.get_sink_lysis()
        self.get_sink_respiration()

        # Net growth at constant QN and QP (C-only heterotrophs, SI-6; stoichiometric adjustment of
        # the assimilation efficiencies as in Kerimoglu et al. 2020). The biomass pays its
        # respiration with assimilated C (SI-6: eff_C * I - R); N and P are not respired. The
        # element that limits the net gain sets the assimilation of the others, whose excess
        # leaves with the unassimilated matter (to DOM and DIM, SI-2 and SI-7):
        #   growth = min(eff_C * I_C - R, eff_N * I_N / QN, eff_P * I_P / QP)
        #   assimilated C = growth + R, assimilated N = QN * growth, assimilated P = QP * growth
        # When R exceeds eff_C * I_C (starvation), growth < 0: the N and P of the catabolised
        # biomass leave by the same route (negative net assimilation of N and P).
        # With coupled_nutrients (option), NH4 and DIP uptake fill the N and P deficit of the C-permitted growth,
        # up to deficit x Monod(nutrient): growth = min(gC, (eff_N I_N + U_N) / QN, (eff_P I_P + U_P) / QP), and
        # the realised uptake is what the retained growth needs (nothing is taken up to be released).
        self.ing_C = sum(self.source_ingestion.C.values())
        growth_C = self.eff_C * self.ing_C - self.sink_respiration.C
        growth = growth_C
        if self.P is not None:
            self.ing_P = sum(self.source_ingestion.P.values())
            growth = min(growth, (self.eff_P * self.ing_P + self._max_uptake('DIP', growth_C)) / self.QP)
        if self.N is not None:
            self.ing_N = sum(self.source_ingestion.N.values())
            growth = min(growth, (self.eff_N * self.ing_N + self._max_uptake('NH4', growth_C)) / self.QN)
        if self.coupled_nutrients is not None:
            if self.N is not None and 'NH4' in self.coupled_nutrients:
                self.source_uptake.N = self.source_uptake.NH4 = max(0., self.QN * growth - self.eff_N * self.ing_N)
            if self.P is not None and 'DIP' in self.coupled_nutrients:
                self.source_uptake.P = max(0., self.QP * growth - self.eff_P * self.ing_P)

        # SOURCE terms of the state equation
        self.source_ing_C_assimilated = growth + self.sink_respiration.C
        if self.N is not None:
            self.source_ing_N_assimilated = self.QN * growth
        if self.P is not None:
            self.source_ing_P_assimilated = self.QP * growth

        # Remaining part to be distributed elsewhere
        self.source_ing_C_unassimilated = self.ing_C - self.source_ing_C_assimilated
        if self.N is not None:
            self.source_ing_N_unassimilated = self.ing_N + self.source_uptake.N - self.source_ing_N_assimilated
            self.source_ing_N_unassimilated_to_dom = self.source_ing_N_unassimilated * self.f_unass_excr
            self.source_ing_N_unassimilated_to_dim = self.source_ing_N_unassimilated - self.source_ing_N_unassimilated_to_dom
        if self.P is not None:
            self.source_ing_P_unassimilated = self.ing_P + self.source_uptake.P - self.source_ing_P_assimilated
            self.source_ing_P_unassimilated_to_dom = self.source_ing_P_unassimilated * self.f_unass_excr
            self.source_ing_P_unassimilated_to_dim = self.source_ing_P_unassimilated - self.source_ing_P_unassimilated_to_dom
        self.source_ing_C_unassimilated_to_dom = self.source_ing_C_unassimilated * self.f_unass_excr
        self.source_ing_C_unassimilated_to_dim = self.source_ing_C_unassimilated - self.source_ing_C_unassimilated_to_dom

        self.C_sources = self.source_ing_C_assimilated
        if self.N is not None:
            self.N_sources = self.source_ing_N_assimilated
        if self.P is not None:
            self.P_sources = self.source_ing_P_assimilated

        return np.array([sources for sources in (self.C_sources, self.N_sources, self.P_sources)
                        if sources is not None], dtype=self.dtype)

    def get_sinks(self, t=None, t_idx=None):
        # SINKS
        self.get_sink_ingestion()

        self._update_prescribed_aggregate(t_idx)

        self.get_sink_vertical_loss()

        # SINK terms of the state equation (SI-6). Respiration has no N or P counterpart: the N
        # and P matching it are left unassimilated in get_sources, so QN and QP stay constant.
        self.C_sinks = (self.sink_ingestion.C +
                        self.sink_respiration.C +
                        self.sink_lysis.C +
                        self.sink_mortality.C +
                        self.sink_vertical_loss.C)

        if self.N is not None:
            self.N_sinks = (self.sink_ingestion.N +
                            self.sink_respiration.N +
                            self.sink_lysis.N +
                            self.sink_mortality.N +
                            self.sink_vertical_loss.N)

        if self.P is not None:
            self.P_sinks = (self.sink_ingestion.P +
                            self.sink_respiration.P +
                            self.sink_lysis.P +
                            self.sink_mortality.P +
                            self.sink_vertical_loss.P)

        return np.array([sinks for sinks in (self.C_sinks, self.N_sinks, self.P_sinks)
                        if sinks is not None], dtype=self.dtype)

    def get_source_ingestion(self):
        """Calculate ingestion for Kerimoglu22 formulation.

        Plain Python on the 3-6 prey rather than numpy arrays: on so few values, building
        the arrays costs more than the arithmetic. The prey carbon is read as float
        (exact), which keeps the float64 arithmetic of the former array version.
        """
        targets = self.coupled_targets
        Cs = [float(t.C) for t in targets]
        pref_C = [self.pref[t.name] * C for t, C in zip(targets, Cs)]

        # Real preferences
        sumpc = sum(pref_C)
        realprefs = [pc / sumpc for pc in pref_C]
        sumrpc = sum(rp * C for rp, C in zip(realprefs, Cs))  # (redundant with sumpc, kept for consistency)

        common_factor = self.C * self.g_max * self.lim_T / (self.K_i + sumrpc)

        # Ingestion per prey, and the N, P, Si that go with it
        ingestion = self.source_ingestion
        ingestion_C = [common_factor * rp * C for rp, C in zip(realprefs, Cs)]
        for t, ing_C in zip(targets, ingestion_C):
            ingestion.C[t.name] = ing_C
            ingestion.N[t.name] = ing_C * t.N / t.C if t.N is not None else 0.
            ingestion.P[t.name] = ing_C * t.P / t.C if t.P is not None else 0.
            ingestion.Si[t.name] = ing_C * t.Si / t.C if t.Si is not None else 0.

        # Diagnostic mirror (gated: empty list -> no-op). See set_coupling.
        for i, name in self._ingestion_mirror:
            setattr(self, f'ing_{name}_C', ingestion_C[i])


    def get_sink_ingestion(self):
        self.sink_ingestion.C = fns.get_all_contributors(self.coupled_consumers, 'source_ingestion', 'C', dkey=self.name)
        if self.N is not None:
            self.sink_ingestion.N = fns.get_all_contributors(self.coupled_consumers, 'source_ingestion', 'N', dkey=self.name)
        if self.P is not None:
            self.sink_ingestion.P = fns.get_all_contributors(self.coupled_consumers, 'source_ingestion', 'P', dkey=self.name)

    def get_sink_respiration(self):
        self.sink_respiration.C = self.C * self.zeta_resp * self.lim_T
        self.sink_respiration.N = 0.
        self.sink_respiration.P = 0.

    def get_sink_lysis(self):
        self.sink_lysis.C = self.C * (self.lysrate_lin + self.C * self.lysrate_quad) * self.lim_T
        if self.N is not None:
            self.sink_lysis.N = self.sink_lysis.C * self.QN
        if self.P is not None:
            self.sink_lysis.P = self.sink_lysis.C * self.QP

    def get_sink_mortality(self):
        self.sink_mortality.C = self.C * (self.mortrate_lin + self.C * self.mortrate_quad) * self.lim_T
        if self.N is not None:
            self.sink_mortality.N = self.sink_mortality.C * self.QN
        if self.P is not None:
            self.sink_mortality.P = self.sink_mortality.C * self.QP

