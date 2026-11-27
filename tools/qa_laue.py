# Author: Haixing Fang
# Email: haixingfang868@gmail.com
"""Capture the actual Laue demo GUI for documentation and visual QA."""
import os
import sys
import tkinter as tk
from PIL import ImageGrab
project = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, project)
from xdiffcalculator import app

root = tk.Tk()
gui = app.Application(root)
settings = dict(app.DEFAULTS, beam_mode='Polychromatic (Laue)', mode='Single orientation', source='W', colour='Relative weight', omega='13', cif='examples/Ni.cif', block='Ni')
for key, value in settings.items():
    gui.vars[key].set(value)
root.geometry('1400x1000+20+20')
gui.show_result(app.calculate(settings))
root.update()
root.after(1000, root.quit)
root.mainloop()
scale_text = [gui.canvas.itemcget(item, 'text') for item in gui.canvas.find_withtag('intensity_scale') if gui.canvas.type(item) == 'text']
assert 'Weight\n[%]' in scale_text, 'Expected relative-weight colour bar.'
image = ImageGrab.grab(window=int(root.frame(), 16))
image.save(os.path.join(project, 'docs', 'images', 'laue_gui.png'))
root.destroy()
