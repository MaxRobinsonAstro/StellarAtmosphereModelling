from astroquery.eso import Eso
import sys
sys.path.append(r'GitHub/StellarAtmosphereModelling')
from pathlib import Path

eso = Eso()

table1 = eso.query_surveys(surveys = ['XSHOOTER'], column_filters = {'proposal_id': '0101.C-0902(A)'})
table2 = eso.query_surveys(surveys = ['XSHOOTER'], column_filters = {'proposal_id': '0102.C-0882(A)'})
print(table1)
print(table2)

file_orig = eso._get_filename_from_response
eso._get_filename_from_response = (lambda response: file_orig(response).replace(':', '-'))

folder = Path(r'C:\Users\mrobinson\GitHub\StellarAtmosphereModelling\Fits')
data_files1 = eso.retrieve_data(table1['dp_id'], destination = folder)
data_files2 = eso.retrieve_data(table2['dp_id'], destination = folder)
