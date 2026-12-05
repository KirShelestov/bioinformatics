"""Render the existing jCE fit and save a portable PyMOL session."""
import json
from pathlib import Path

import pymol
from pymol import cmd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'visualization'
OUT.mkdir(exist_ok=True)
pymol.finish_launching(['pymol', '-cq'])
cmd.reinitialize()
cmd.load(str(ROOT / 'alignment/jce_superposed.pdb'), 'jce_superposed')
cmd.create('RoseTTAFold2', 'jce_superposed and chain A')
cmd.create('AlphaFold2', 'jce_superposed and chain B')
cmd.delete('jce_superposed')
cmd.hide('everything', 'all')
cmd.dss('all')
cmd.show('cartoon', 'all')
cmd.set_color('rf2_orange', [0.961, 0.620, 0.043])
cmd.set_color('af2_blue', [0.145, 0.388, 0.922])
cmd.color('rf2_orange', 'chain A')
cmd.color('af2_blue', 'chain B')
cmd.bg_color('white')
cmd.set('orthoscopic', 1)
cmd.set('ray_shadows', 0)
cmd.set('depth_cue', 0)
cmd.set('antialias', 2)
cmd.set('cartoon_fancy_helices', 1)
cmd.set('cartoon_transparency', 0.12)
cmd.set('specular', 0.2)
cmd.set('ray_opaque_background', 1)
cmd.set('opaque_background', 1)
cmd.orient('all')
cmd.zoom('all', 5)
view = cmd.get_view()
cmd.png(str(OUT / 'jce_overlay_front.png'), width=1600, height=1200, dpi=180, ray=1)
cmd.turn('y', 90)
cmd.png(str(OUT / 'jce_overlay_side.png'), width=1600, height=1200, dpi=180, ray=1)
cmd.set_view(view)
cmd.save(str(OUT / 'jce_alignment.pse'))
(OUT / 'pymol_view.json').write_text(json.dumps(list(view), indent=2))

secondary = {}
for name in ['RoseTTAFold2', 'AlphaFold2']:
    residues = cmd.get_model(name + ' and name CA').atom
    runs = []
    for atom in residues:
        ss = atom.ss or 'L'
        residue = int(atom.resi)
        if runs and runs[-1]['type'] == ss and residue == runs[-1]['end'] + 1:
            runs[-1]['end'] = residue
        else:
            runs.append({'type': ss, 'begin': residue, 'end': residue})
    secondary[name] = runs
(OUT / 'secondary_structure.json').write_text(json.dumps(secondary, indent=2))
print('PyMOL version:', cmd.get_version())
print('Saved session:', OUT / 'jce_alignment.pse')
cmd.quit()
