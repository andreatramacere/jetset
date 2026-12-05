import pytest
import numpy as np
from .base_class import TestBase
from jetset.jet_model import Jet
from jetset.jetkernel import jetkernel as BlazarSED
from jetset.jet_kernel_tools import get_spectral_c_array_read_only

class TestJets(TestBase):

    def integration_suite(self,plot=False):
        self.test_jet(plot=plot)
        self.test_build_bessel(plot=plot)
        
        self.test_set_N_from_nuFnu(plot=plot)
        
    def test_build_bessel(self,plot=False):
        print('--------> test_build_bessel',plot)
        
        Jet().eval()

    def test_blr_seed_spectrum_frequencies(self):
        """BLR reprocessing preserves the disk spectrum at each BLR frequency."""
        jet = Jet(beaming_expr='bulk_theta', clean_work_dir=False)
        jet.add_EC_component(['EC_Disk', 'EC_BLR'], disk_type='MultiBB')
        for name, value in dict(
                L_Disk=1E46, M_BH=1E9, R_inner_Sw=3.0,
                R_ext_Sw=500.0, accr_eff=0.08, tau_BLR=0.1,
                R_BLR_in=3E17, R_BLR_out=3.3E17, R_H=1E17,
                BulkFactor=10.0, theta=0.1, z_cosm=0.1).items():
            jet.set_par(name, val=value)
        jet.set_seed_nu_size(100)
        blob = jet._blob
        blob.core.nu_planck_min_factor = 1E-4
        blob.core.emiss_lim = 1E-120

        for max_factor in (100.0, 10.0):
            blob.core.nu_planck_max_factor = max_factor
            jet.set_external_fields()
            nu_blr, luminosity_blr = get_spectral_c_array_read_only(
                blob.BLR.spec.nu_DRF, blob.BLR.spec.L_nu_DRF,
                blob.core.nu_seed_size)
            # Ensure the wide-grid case exercises the original index mismatch.
            if max_factor == 100.0:
                assert blob.Disk.spec.NU_INT_MAX < blob.core.nu_seed_size - 1

            reprocessing = blob.BLR.tau_BLR / (
                blob.BLR.R_BLR_out - blob.BLR.R_BLR_in)
            expected = reprocessing * np.array([
                BlazarSED.eval_Disk_L_nu(blob, float(nu)) for nu in nu_blr])
            assert np.all(np.isfinite(luminosity_blr))
            assert np.all(np.isfinite(expected))
            assert expected.max() > 0
            np.testing.assert_allclose(
                luminosity_blr, expected, rtol=1E-8, atol=0,
                err_msg=f'BLR seed frequencies: max factor {max_factor:g}')

    def test_jet(self,plot=False):
        print('--------> test_jet',plot)
       
        j=Jet()
        j.eval()

        sum1 = j.spectral_components.Sum.SED.nuFnu
        if plot is True:
            j.plot_model()
            j.emitters_distribution.plot()
            j.emitters_distribution.plot2p()
            j.emitters_distribution.plot3p()
            j.emitters_distribution.plot3p(energy_unit='eV')
            j.emitters_distribution.plot3p(energy_unit='erg')

        j.energetic_report()
        assert('U_p_target' not in j.energetic_dict.keys())
        np.testing.assert_allclose(j.energetic_dict['U_e'],j.emitters_distribution.eval_U(),rtol=1E-2)
        j.save_model('test_jet.pkl')
        
        j_new=Jet.load_model('test_jet.pkl')
        j_new.eval()
        sum2 = j_new.spectral_components.Sum.SED.nuFnu
        np.testing.assert_allclose(sum2, sum1, rtol=1E-5)
        j_new.energetic_report()
        assert('U_p_target' not in j_new.energetic_dict.keys())
        np.testing.assert_allclose(j_new.energetic_dict['U_e'],j_new.emitters_distribution.eval_U(),rtol=1E-2)

    def test_set_N_from_nuFnu(self,plot=False):
        print('--------> test_set_N_from_nuFnu',plot)
      
        nu = 1E15
        nuFnu = 1E-15
        j = Jet()
        j.set_N_from_nuFnu(nuFnu_obs=nuFnu,nu_obs=nu)
        y = j.eval(nu=np.array(nu), get_model=True)
        np.testing.assert_allclose(y, nuFnu, rtol=1E-2)

    def test_synch_ssa_pitch_angle_average(self):
        """The averaged kernel agrees with isotropically averaged fixed kernels."""
        jet = Jet(clean_work_dir=False)
        jet.spectral_components.SSC.state = 'off'
        jet.set_gamma_grid_size(401)
        jet.set_blob()
        blob = jet._blob
        blob.core.do_Sync = 2
        frequencies = np.logspace(7, 13, 25)  # Blob-frame Hz; thick through thin.

        def coefficients():
            emissivity = np.array([
                BlazarSED.j_nu_Sync(blob, float(nu)) for nu in frequencies])
            absorption = np.array([
                BlazarSED.alfa_nu_Sync(blob, float(nu)) for nu in frequencies])
            return emissivity, absorption

        blob.core.Sync_kernel = 1
        BlazarSED.InitRadiative(blob, 0)
        j_ave, alpha_ave = coefficients()

        # Isotropy makes mu = cos(psi) uniform. Symmetry reduces the average
        # to integral_0^1 dmu; the quadrature weights therefore sum to one.
        nodes, weights = np.polynomial.legendre.leggauss(64)
        j_fixed = np.zeros_like(j_ave)
        alpha_fixed = np.zeros_like(alpha_ave)
        blob.core.Sync_kernel = 0
        for mu, weight in zip((nodes + 1.0) / 2.0, weights / 2.0):
            blob.Sync.sin_psi = float(np.sqrt(1.0 - mu * mu))
            BlazarSED.InitRadiative(blob, 0)
            j, alpha = coefficients()
            j_fixed += weight * j
            alpha_fixed += weight * alpha

        np.testing.assert_allclose(j_fixed, j_ave, rtol=5E-3, atol=0)
        np.testing.assert_allclose(alpha_fixed, alpha_ave, rtol=5E-3, atol=0)
        tau = 2.0 * blob.core.R_sync_self_abs * alpha_ave
        assert tau.max() > 10.0
        assert tau.min() < 0.1

        # Average coefficients before transfer: averaging absorbed intensities
        # instead would describe a different magnetic-field geometry.
        def emission(emissivity, absorption):
            return np.array([
                BlazarSED.eval_S_nu_Sync(blob, float(j), float(alpha))
                for j, alpha in zip(emissivity, absorption)])

        np.testing.assert_allclose(
            emission(j_fixed, alpha_fixed), emission(j_ave, alpha_ave),
            rtol=5E-3, atol=0)

    def test_synch_pol(self):
        p=2.0
        jet=Jet(name='test',electron_distribution='plc')
        jet.spectral_components.SSC.state='off'
        # we remove self-abs for testing asymptotic behavior
        jet.spectral_components.Sync.state='on'
        jet.parameters.p.val=p
        nu_range=np.logspace(10,22,50)
        p_nu,nuF_nu=jet.eval_synch_pol(nu_range)
        th_pol_power_law=(p+1)/(p+7/3)
        np.testing.assert_allclose(p_nu[:10],th_pol_power_law,rtol=0.1,atol=0.1)

class TestJetHadronic(TestBase):

    def integration_suite(self,plot=False):
        self.test_hadronic_jet(plot=plot)

    def test_hadronic_jet(self,plot=False):
        hadronic_func(plot)

def hadronic_func(plot):
    print('--------> test_hadronic_jet',plot)
        
    j = Jet(proton_distribution='plc')
    j.parameters.gmin.val = 2
    j.parameters.gmax.val = 1E8
    j.parameters.NH_pp.val = 1E10
    j.parameters.N.val = 1E1
    j.parameters.B.val = 80

    j.parameters.p.val = 2.5
    j.eval()
    j.show_model()

    j.eval()
    j.energetic_report(verbose=False)
    assert('U_p_cold' not in j.energetic_dict.keys())
    np.testing.assert_allclose(j.energetic_dict['U_p'],j.emitters_distribution.eval_U(),rtol=1E-2)

    sum1=j.spectral_components.Sum.SED.nuFnu
    if plot is True:
        j.plot_model()
    
    j.save_model('test_jet_hadronic.pkl')
    
    
    j_new = Jet.load_model('test_jet_hadronic.pkl')
    j_new.eval()
    sum2 = j_new.spectral_components.Sum.SED.nuFnu
    np.testing.assert_allclose(sum2,sum1, rtol=1E-5)
    j_new.energetic_report(verbose=False)
    assert('U_p_cold' not in j_new.energetic_dict.keys())   
    np.testing.assert_allclose(j_new.energetic_dict['U_p'],j_new.emitters_distribution.eval_U(),rtol=1E-2)
