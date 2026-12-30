from pathlib import Path
from PIL import Image
import sys
src=Path(__file__).resolve().parent
thin='--thin' in sys.argv
files=sorted((src/("mobile-thin" if thin else "mobile-frames")).glob("???.png"))
assert len(files)==(48 if thin else 240)
def read(i):
    with Image.open(files[i]) as pic:
        return pic.convert('RGB')
im=read(0)
w,h=im.size
montage=Image.new('RGB',(w*2,h*2))
for j,i in enumerate((0,6,21,47) if thin else (0,31,101,238)):
    montage.paste(read(i),(j%2*w,j//2*h))
palette=montage.quantize(colors=208,method=Image.Quantize.MEDIANCUT)
def frame(i):
    return read(i).quantize(palette=palette,dither=Image.Dither.NONE)
path=src.parent/("Mobile-callers-thin.gif" if thin else "Mobile-callers.gif")
frame(0).save(path,save_all=True,append_images=(frame(i) for i in range(1,len(files))),optimize=False,loop=0,duration=350 if thin else 250,disposal=1)
with Image.open(path) as animation:
    assert animation.n_frames==len(files) and animation.info["loop"]==0
    animation.seek(len(files)-1)
    animation.load()
    print(animation.size,animation.n_frames,path.stat().st_size)
