#!/usr/bin/env python3
"""Fetch NOAA CO-OPS harmonic constants for the Katrina-mesh stations.

    python3 tools/noaa_harcon.py tools/noaa_harcon_katrina.json

Writes {station id: {name, lon, lat, cons: {M2: [amp_m, phase_GMT_deg], ...}}}.
Only station ids are sent to the NOAA metadata API.
"""
import json, sys, urllib.request

stations = {
    '8410140': 'Eastport ME', '8413320': 'Bar Harbor ME', '8418150': 'Portland ME',
    '8443970': 'Boston MA', '8447930': 'Woods Hole MA', '8518750': 'The Battery NY',
    '8534720': 'Atlantic City NJ', '8665530': 'Charleston SC', '8670870': 'Fort Pulaski GA',
    '8723214': 'Virginia Key FL', '8724580': 'Key West FL', '8726520': 'St Petersburg FL',
    '8729840': 'Pensacola FL', '8735180': 'Dauphin Island AL', '8761724': 'Grand Isle LA',
    '8771450': 'Galveston Pier 21 TX', '8775870': 'Corpus Christi TX', '2695540': 'Bermuda',
    '9755371': 'San Juan PR',
}
base = 'https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/'
out = {}
for sid, name in stations.items():
    try:
        st = json.load(urllib.request.urlopen(base + sid + '.json', timeout=30))['stations'][0]
        hc = json.load(urllib.request.urlopen(base + sid + '/harcon.json?units=metric', timeout=30))
        cons = {c['name']: (c['amplitude'], c['phase_GMT']) for c in hc['HarmonicConstituents']}
        out[sid] = dict(name=name, lon=st['lng'], lat=st['lat'],
                        cons={k: cons[k] for k in ('M2', 'S2', 'N2', 'K1', 'O1', 'Q1') if k in cons})
        print(sid, name, st['lng'], st['lat'], 'M2', out[sid]['cons'].get('M2'))
    except Exception as e:  # report and continue
        print(sid, name, 'FAILED', e)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
