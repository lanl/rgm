#
# Reflector shapes, compared on models that share their faults: the bottom
# reflector of each model has another shape, and the layers above it follow
# it. The images are dip-independent, so steep limbs are imaged. The panels are
# plotted with pymplot into the folder output_reflector_shape, and assembled
# there into the figures reflector_shape_2d.png and reflector_shape_3d.png.
#
# For gaussian and cauchy, the bump heights are drawn from refl_height. A range
# that does not start at zero, such as [40, 80], gives bumps of similar height;
# the relief within the model is still 80 - 40 = 40.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rgm
from pymplot import showmatrix, showslice

os.makedirs('output_reflector_shape', exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 16})

# ==================================================================
# 2D models

models2 = [
    ('flat', 'Flat',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='random', refl_shape_top='same', refl_height=[0.0, 0.0], refl_height_top=[0.0, 0.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Smoothed random noise
    ('random', 'Random',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='random', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Perlin noise is multiscale; a small smoothing length keeps its fine scales
    ('perlin', 'Perlin',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='perlin', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              refl_smooth=2.0, yn_dip_independent=True, noise_level=0.0)),
    # Bumps
    ('gaussian', 'Gaussian',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='gaussian', refl_shape_top='same', refl_height=[40.0, 80.0], refl_height_top=[0.0, 12.0],
              ng=4, refl_sigma2=[15.0, 30.0],
              yn_dip_independent=True, noise_level=0.0)),
    ('cauchy', 'Cauchy',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='cauchy', refl_shape_top='same', refl_height=[40.0, 80.0], refl_height_top=[0.0, 12.0],
              ng=4, refl_sigma2=[15.0, 30.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Skewed bumps: steep on the same side, on a smooth background
    ('gaussian_skew', 'Skewed Gaussian',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='gaussian', refl_shape_top='same', refl_height=[40.0, 80.0], refl_height_top=[0.0, 12.0],
              ng=4, refl_sigma2=[15.0, 30.0], refl_skew=[0.4, 0.7], refl_skew_common=True, refl_background=0.2,
              yn_dip_independent=True, noise_level=0.0)),
    # Skewed bumps: each steep on its own random side
    ('cauchy_skew', 'Skewed Cauchy',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='cauchy', refl_shape_top='same', refl_height=[40.0, 80.0], refl_height_top=[0.0, 12.0],
              ng=4, refl_sigma2=[15.0, 30.0], refl_skew=[0.3, 0.6], refl_background=0.25,
              yn_dip_independent=True, noise_level=0.0)),
    # Fold trains
    ('fold', 'Fold, symmetric',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              refl_fold_lambda=[110.0, 130.0], refl_fold_crest=[0.0, 0.0], refl_fold_vergence=[0.0, 0.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Crest > 0: sharp anticlines and broad synclines
    ('fold_sharp', 'Fold, sharp anticlines',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              refl_fold_lambda=[110.0, 130.0], refl_fold_crest=[0.2, 0.25], refl_fold_vergence=[0.3, 0.4],
              yn_dip_independent=True, noise_level=0.0)),
    # Crest < 0: broad (box) anticlines and sharp synclines
    ('fold_box', 'Fold, box anticlines',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              refl_fold_lambda=[110.0, 130.0], refl_fold_crest=[-0.25, -0.2], refl_fold_vergence=[0.3, 0.4],
              yn_dip_independent=True, noise_level=0.0)),
    # Strong vergence with planar limbs
    ('fold_limb', 'Fold, verging limbs',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 40.0], refl_height_top=[0.0, 12.0],
              refl_fold_lambda=[110.0, 130.0], refl_fold_crest=[0.0, 0.0], refl_fold_vergence=[0.5, 0.5],
              refl_fold_mode='limb', yn_dip_independent=True, noise_level=0.0)),
    # A flat top reflector: the layers blend the two shapes, so the folds fade upward
    ('fold_fade', 'Fold, fading upward',
     rgm.rgm2(n1=201, n2=401, nl=60, nf=3, seed=1357, dip=[60.0, 120.0], disp=[5.0, 12.0], lwv=0.3, lwh=0.2,
              refl_shape='fold', refl_shape_top='random', refl_height=[0.0, 40.0], refl_height_top=[0.0, 0.0],
              refl_fold_lambda=[110.0, 130.0], refl_fold_crest=[0.0, 0.1], refl_fold_vergence=[0.2, 0.3],
              yn_dip_independent=True, noise_level=0.0)),
]

# Every panel is clipped at twice the standard deviation of its image
for tag, title, p in models2:
    p.generate()
    showmatrix(p.image, colormap='binary', clip=2*p.image.std(), imageonly=True,
               outfile='output_reflector_shape/2d_%s.png' % tag)
    p.free()
print('2D reflector shapes done')

# ==================================================================
# 3D models, with faults whose strike varies

models3 = [
    ('random', 'Random',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='random', refl_shape_top='same', refl_height=[0.0, 45.0], refl_height_top=[0.0, 15.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Perlin noise is multiscale; a small smoothing length keeps its fine scales
    ('perlin', 'Perlin',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='perlin', refl_shape_top='same', refl_height=[0.0, 45.0], refl_height_top=[0.0, 15.0],
              refl_smooth=2.0, yn_dip_independent=True, noise_level=0.0)),
    # Domes
    ('gaussian', 'Gaussian',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='gaussian', refl_shape_top='same', refl_height=[45.0, 90.0], refl_height_top=[0.0, 15.0],
              ng=6, refl_sigma2=[20.0, 35.0], refl_sigma3=[20.0, 35.0],
              yn_dip_independent=True, noise_level=0.0)),
    ('cauchy', 'Cauchy',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='cauchy', refl_shape_top='same', refl_height=[45.0, 90.0], refl_height_top=[0.0, 15.0],
              ng=6, refl_sigma2=[20.0, 35.0], refl_sigma3=[20.0, 35.0],
              yn_dip_independent=True, noise_level=0.0)),
    # Ridges elongated along rotated axes and steep on the same side, on a smooth background
    ('gaussian_skew', 'Skewed Gaussian ridges',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='gaussian', refl_shape_top='same', refl_height=[45.0, 90.0], refl_height_top=[0.0, 15.0],
              rotate_fold=True, ng=5, refl_sigma2=[15.0, 25.0], refl_sigma3=[50.0, 90.0],
              refl_skew=[0.4, 0.7], refl_skew_common=True, refl_background=0.2,
              yn_dip_independent=True, noise_level=0.0)),
    # Elongated domes, each steep on its own random side
    ('cauchy_skew', 'Skewed Cauchy domes',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='cauchy', refl_shape_top='same', refl_height=[45.0, 90.0], refl_height_top=[0.0, 15.0],
              rotate_fold=True, ng=5, refl_sigma2=[20.0, 30.0], refl_sigma3=[35.0, 55.0],
              refl_skew=[0.3, 0.6], refl_background=0.15,
              yn_dip_independent=True, noise_level=0.0)),
    # Fold train: the anticlines plunge out along strike and the fold axes bend
    ('fold', 'Fold train, plunging',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 45.0], refl_height_top=[0.0, 15.0],
              refl_fold_lambda=[70.0, 90.0], refl_fold_crest=[0.15, 0.25], refl_fold_vergence=[0.3, 0.3],
              refl_fold_strike=[155.0, 165.0], refl_fold_plunge=0.8, refl_fold_wobble=0.2,
              yn_dip_independent=True, noise_level=0.0)),
    # Broad anticlines and sharp synclines (crest < 0)
    ('fold_box', 'Box folds',
     rgm.rgm3(n1=151, n2=251, n3=251, nl=45, nf=3, seed=2468, dip=[60.0, 120.0], disp=[4.0, 10.0],
              delta_strike=[15.0, 25.0], lwv=0.3,
              refl_shape='fold', refl_shape_top='same', refl_height=[0.0, 45.0], refl_height_top=[0.0, 15.0],
              refl_fold_lambda=[60.0, 80.0], refl_fold_crest=[-0.25, -0.2], refl_fold_vergence=[0.4, 0.4],
              refl_fold_strike=[150.0, 170.0],
              yn_dip_independent=True, noise_level=0.0)),
]

# The 3D panels show a depth slice at three quarters of the depth in front of
# the two vertical slices at the far sides of the volume. showslice with render='3d'
# ends with exit() after writing the file, which is caught here to continue.
for tag, title, q in models3:
    q.generate()
    clip = 2*q.image.std()
    try:
        showslice(q.image, colormap='binary', cmin=-clip, cmax=clip, render='3d',
                  slice1=3*q.image.shape[0]//4, slice2=q.image.shape[1] - 2, slice3=q.image.shape[2] - 2,
                  outfile='output_reflector_shape/3d_%s.png' % tag)
    except SystemExit:
        pass
    q.free()
    print('3D %s done' % tag)

# ==================================================================
# Figures: two panels per row, each with its title on top, and the 3D
# renderings cropped to the box of their content. The layout is in inches:
# panel width pw and height ph, title height th, and gap between the panels.

for dim, models in [('2d', models2), ('3d', models3)]:

    panels = [plt.imread('output_reflector_shape/%s_%s.png' % (dim, tag)) for tag, title, model in models]
    if dim == '3d':
        r0, r1, c0, c1 = 10000, 0, 10000, 0
        for img in panels:
            r, c = (img[:, :, :3].min(axis=2) < 0.98).nonzero()
            r0, r1, c0, c1 = min(r0, r.min()), max(r1, r.max()), min(c0, c.min()), max(c1, c.max())
        panels = [img[r0:r1 + 1, c0:c1 + 1] for img in panels]

    ncol = 2
    nrow = len(models)//ncol
    pw = 5.0
    ph = pw*panels[0].shape[0]/panels[0].shape[1]
    th, gap = 0.4, 0.08
    fw = ncol*pw + (ncol - 1)*gap + 0.1
    fh = nrow*(th + ph) + 0.05
    fig = plt.figure(figsize=(fw, fh))
    for k, (tag, title, model) in enumerate(models):
        i, j = k//ncol, k % ncol
        x = 0.05 + j*(pw + gap)
        y = fh - (i + 1)*(th + ph)
        ax = fig.add_axes([x/fw, y/fh, pw/fw, ph/fh])
        ax.imshow(panels[k], interpolation='antialiased')
        ax.set_xticks([])
        ax.set_yticks([])
        if dim == '3d':
            ax.axis('off')
        fig.text((x + 0.5*pw)/fw, (y + ph + 0.45*th)/fh, title, ha='center', va='center')
    fig.savefig('output_reflector_shape/reflector_shape_%s.png' % dim, dpi=200)
    plt.close(fig)
