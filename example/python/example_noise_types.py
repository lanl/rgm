#
# Noise types of the seismic image, all on the same model: no noise; the three
# kinds of smoothed random noise (normal, uniform, exp); normal noise added
# before the PSF convolution; the wavenumber noise (a random filter of the image
# spectrum); and the migration noise (random noise after a fast Stolt
# migration) for four values of its growth with depth, at a higher level, and
# together with uneven illumination and trace jitter. The panels are plotted
# with pymplot into the folder output_noise_types, and assembled there into the
# figure noise_types_2d.png.
#
# noise_level has a different meaning for each type: the ratio of the noise
# peak to the image peak for normal, uniform and exp (to the reflectivity peak
# with yn_conv_noise), the threshold of the spectral mask for wavenumber, and
# the ratio of the noise RMS to the image RMS for migration. The levels below
# give noise of about the same strength, except for wavenumber, which also
# weakens the image.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rgm
from pymplot import showmatrix

os.makedirs('output_noise_types', exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 16})

# ==================================================================
# Models: the same model in every panel

models = [
    ('clean', 'No noise',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_level=0.0)),
    ('normal', 'Normal',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='normal', noise_level=0.1)),
    ('uniform', 'Uniform',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='uniform', noise_level=0.1)),
    ('exp', 'Exp',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='exp', noise_level=0.15)),
    # The noise is added to the reflectivity, so it gets the wavelet of the image
    ('conv', 'Normal, convolved with the PSF',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='normal', noise_level=0.08, yn_conv_noise=True)),
    # A random filter of the image spectrum
    ('wavenumber', 'Wavenumber',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='wavenumber', noise_level=0.3)),
    # Migration noise with the same level at all depths (the default)
    ('gain0', 'Migration, gain = 0 (default)',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.3, noise_migration_gain=0.0)),
    # Migration noise that grows with depth, from slowly to fast
    ('gain1', 'Migration, gain = 1',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.3, noise_migration_gain=1.0)),
    ('gain2', 'Migration, gain = 2',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.3, noise_migration_gain=2.0)),
    ('gain4', 'Migration, gain = 4',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.3, noise_migration_gain=4.0)),
    # Stronger migration noise, with gain = 2
    ('level', 'Migration, level = 0.6',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.6, noise_migration_gain=2.0)),
    # Migration noise with gain = 2, uneven illumination, and trace jitter
    ('effects', 'Migration, illumination, and jitter',
     rgm.rgm2(n1=401, n2=801, nl=100, nf=5, seed=5104, dip=[55.0, 125.0], disp=[5.0, 16.0],
              lwv=0.4, lwh=0.2, refl_shape='gaussian', refl_shape_top='random', ng=3,
              refl_height=[0.0, 70.0], refl_height_top=[0.0, 15.0], f0_bottom=70.0,
              yn_salt=True, nsalt=3, salt_radius=[45.0, 90.0], salt_top_z=[0.3, 0.6],
              unconf=1, unconf_nl=0, unconf_z=[0.07, 0.1], unconf_height=[5.0, 30.0],
              noise_type='migration', noise_level=0.3, noise_migration_gain=2.0,
              illum_level=0.35, jitter_shift=[0.8, 0.25], jitter_gain=0.05)),
]

# Every panel is clipped at twice the standard deviation of its image
for tag, title, p in models:
    p.generate()
    showmatrix(p.image, colormap='binary', clip=2*p.image.std(), imageonly=True,
               outfile='output_noise_types/2d_%s.png' % tag)
    p.free()

# ==================================================================
# Figure: two panels per row, each with its title on top. The layout is in
# inches: panel width pw and height ph, title height th, and gap between the
# panels.

panels = [plt.imread('output_noise_types/2d_%s.png' % tag) for tag, title, model in models]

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
    fig.text((x + 0.5*pw)/fw, (y + ph + 0.45*th)/fh, title, ha='center', va='center')
fig.savefig('output_noise_types/noise_types_2d.png', dpi=200)
plt.close(fig)
