"""dr11_cone for the DR11 north region (BASS/MzLS, Dec>32). Used by vetgen.yml, which passes no DATASET."""
import os
os.environ["DATASET"] = "north"
from dr11_cone import *
