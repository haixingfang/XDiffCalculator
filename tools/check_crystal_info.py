# Author: Haixing Fang
# Email: haixingfang868@gmail.com
"""Check space-group typography and capture the updated application controls."""
import os
import sys
import tkinter as tk
import unicodedata
import gemmi
from PIL import ImageGrab
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from xdiffcalculator import app
from xdiffcalculator.diffraction import space_group_metadata

for number in range(1, 231):
    group = gemmi.SpaceGroup(number)
    description = space_group_metadata(group)
    plain = unicodedata.normalize('NFKD', description['short_name'])
    for digit in '12346':
        plain = plain.replace(digit + '\u0305', '-' + digit)
    expected = group.short_name()
    if expected.startswith('H'):
        expected = 'R' + expected[1:]
    assert plain == expected, (number, plain, expected)

root = tk.Tk()
gui = app.Application(root)
root.geometry('1260x900+20+20')
gui.vars['beam_mode'].set('Polychromatic (Laue)')
gui.vars['mode'].set('Single orientation')
gui.update_beam_inputs()
gui.update_crystal_info()
root.update()
root.after(800, root.quit)
root.mainloop()
ImageGrab.grab(window=int(root.frame(), 16)).save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'crystal_info_preview.png'))
root.destroy()
print('Checked short symbols for all 230 space groups and saved GUI preview.')
