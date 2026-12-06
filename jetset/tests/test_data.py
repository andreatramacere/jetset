import  pytest
from .base_class import TestBase

class TestData(TestBase):

    def integration_suite(self,plot=False):
        self._all(plot=plot)

    def test_data_loader(self,plot=True,sed_number=2):
        load_data_tool(plot=plot,sed_number=sed_number)
    

    def test_data_loader_keeps_default_units(self,plot=False):
        from astropy import units as u
        from astropy.units import cds
        from jetset.data_loader import Data
        from jetset.test_data_helper import test_SEDs

        data = Data.from_file([s for s in test_SEDs if 'Mrk501_EBL_ABS' in s][0])
        assert data.table['T_start'].unit == cds.MJD
        # loading data must not replace astropy's default unit registry
        assert u.Unit('Fr') == u.Fr
        assert u.Unit('G') == u.G

    def test_data_from_numpy(self,plot=False):
        pass

    def test_data_from_table(self,plot=False):
        pass

    
def load_data_tool(plot=True,sed_number=2):

    from jetset.data_loader import ObsData, Data
    from jetset.test_data_helper import test_SEDs

    data = Data.from_file(test_SEDs[0])
    sed_data = ObsData(data_table=data)
    sed_data.show_data_sets()
    sed_data.filter_data_set('-1', exclude=True)
    sed_data.show_data_sets()
    sed_data.reset_data()
    sed_data.show_data_sets()
    sed_data.filter_data_set('-1', exclude=False)
    sed_data.show_data_sets()
    sed_data.reset_data()

    data=Data.from_file(test_SEDs[sed_number])
    

    sed_data=ObsData(data_table=data)
    sed_data.group_data(bin_width=0.2)
    print('sed file->',test_SEDs[sed_number])
    sed_data.add_systematics(0.1,[10.**6,10.**29])
    if plot is True:
        p=sed_data.plot_sed()
    sed_data.save('test_sed_data.pkl')
    sed_data=ObsData.load('test_sed_data.pkl')
    return sed_data
    