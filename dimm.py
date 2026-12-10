from astroquery.eso import Eso

eso = Eso()

table1 = eso.query_instrument()
print(table1)