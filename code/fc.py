"""Reader for ECMWF open data (GRIB messages by byte range)."""
import sys
from wb import get
import json, numpy as np, eccodes as ec
B="https://storage.googleapis.com/ecmwf-open-data/"
def index(d,m,step):
    b=get(f"{B}{d}/00z/{m}/0p25/oper/{d}000000-{step}h-oper-fc.index")
    if b is None: return None
    o={}
    for l in b.decode().strip().split('\n'):
        x=json.loads(l)
        if x['levtype']=='sfc': o[x['param']]=(x['_offset'],x['_length'])
    return o
def field(d,m,step,ix,p):
    o,n=ix[p]
    b=get(f"{B}{d}/00z/{m}/0p25/oper/{d}000000-{step}h-oper-fc.grib2",headers={'Range':f'bytes={o}-{o+n-1}'})
    h=ec.codes_new_from_message(b)
    try:
        v=ec.codes_get_values(h); meta=(ec.codes_get(h,'latitudeOfFirstGridPointInDegrees'),ec.codes_get(h,'longitudeOfFirstGridPointInDegrees'),ec.codes_get(h,'Ni'),ec.codes_get(h,'Nj'),ec.codes_get(h,'shortName'),ec.codes_get(h,'stepRange'),ec.codes_get(h,'units'),ec.codes_get(h,'packingType'))
    finally: ec.codes_release(h)
    return v.reshape(721,1440),meta
