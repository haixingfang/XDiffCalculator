# Author: Haixing Fang
# Email: haixingfang868@gmail.com
"""Capture the actual demo application window for the README."""
import os
import sys
import tkinter as tk
from PIL import ImageGrab

project_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, project_dir)
from xdiffcalculator import app

root = tk.Tk()
application = app.Application(root)
root.geometry('1400x1000+20+20')
application.vars['cif'].set(os.path.join('examples', 'Fe_bcc.cif'))
application.show_result(app.calculate(dict(app.DEFAULTS, cif=os.path.join('examples', 'Fe_bcc.cif'))))
root.update()
application.plot_panes.sash_place(0, 0, 710)
root.update()
root.after(1000, root.quit)
root.mainloop()
root.update()
image = ImageGrab.grab(window=int(root.frame(), 16))
destination = os.path.join(project_dir, 'docs', 'images', 'gui.png')
os.makedirs(os.path.dirname(destination), exist_ok=True)
image.save(destination)
print('Captured {} pixels to {}'.format(image.size, destination))
root.destroy()
