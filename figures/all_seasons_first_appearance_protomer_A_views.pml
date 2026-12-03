load "/Users/Chen/workspace/flu-project/data/structure/structure.cif", ha
hide everything, all
bg_color white
set ray_opaque_background, on
set antialias, 2
show cartoon, ha and chain A
color gray70, ha and chain A
set_color year_2021_22, [0.0, 0.45, 0.7]
select drift_sites_2021_22, ha and chain A and name CA and resi 29+64+106+123+130+139A+146+151+165+170+182+195+196+216+225+233+259+268+269+278+285+316+522+538+565+584+617+620+626
show spheres, drift_sites_2021_22
color year_2021_22, drift_sites_2021_22
set_color year_2022_23, [0.84, 0.37, 0.0]
select drift_sites_2022_23, ha and chain A and name CA and resi 58+104+118+144+161+166+203+282+329+593+646+663
show spheres, drift_sites_2022_23
color year_2022_23, drift_sites_2022_23
set_color year_2023_24, [0.0, 0.62, 0.45]
select drift_sites_2023_24, ha and chain A and name CA and resi 48+57+80+96+131+178+206+218+611+616+638
show spheres, drift_sites_2023_24
color year_2023_24, drift_sites_2023_24
set_color year_2024_25, [0.8, 0.47, 0.65]
select drift_sites_2024_25, ha and chain A and name CA and resi 45+55+78+93+148+175+199+270+291+310
show spheres, drift_sites_2024_25
color year_2024_25, drift_sites_2024_25
set_color year_2025_26, [0.9, 0.62, 0.0]
select drift_sites_2025_26, ha and chain A and name CA and resi 138+164+214+232+290+578
show spheres, drift_sites_2025_26
color year_2025_26, drift_sites_2025_26
set sphere_scale, 0.65
set label_color, black
set label_outline_color, white
set label_size, 9
set label_connector, on
label (ha and chain A and name CA and resi 29), "19"
label (ha and chain A and name CA and resi 45), "35"
label (ha and chain A and name CA and resi 48), "38"
label (ha and chain A and name CA and resi 55), "45"
label (ha and chain A and name CA and resi 57), "47"
label (ha and chain A and name CA and resi 58), "48"
label (ha and chain A and name CA and resi 64), "54"
label (ha and chain A and name CA and resi 78), "68"
label (ha and chain A and name CA and resi 80), "70"
label (ha and chain A and name CA and resi 93), "83"
label (ha and chain A and name CA and resi 96), "86"
label (ha and chain A and name CA and resi 104), "94"
label (ha and chain A and name CA and resi 106), "96"
label (ha and chain A and name CA and resi 118), "108"
label (ha and chain A and name CA and resi 123), "113"
label (ha and chain A and name CA and resi 130), "120"
label (ha and chain A and name CA and resi 131), "121"
label (ha and chain A and name CA and resi 138), "128"
label (ha and chain A and name CA and resi 139A), "130"
label (ha and chain A and name CA and resi 144), "135"
label (ha and chain A and name CA and resi 146), "137"
label (ha and chain A and name CA and resi 148), "139"
label (ha and chain A and name CA and resi 151), "142"
label (ha and chain A and name CA and resi 161), "152"
label (ha and chain A and name CA and resi 164), "155"
label (ha and chain A and name CA and resi 165), "156"
label (ha and chain A and name CA and resi 166), "157"
label (ha and chain A and name CA and resi 170), "161"
label (ha and chain A and name CA and resi 175), "166"
label (ha and chain A and name CA and resi 178), "169"
label (ha and chain A and name CA and resi 182), "173"
label (ha and chain A and name CA and resi 195), "186"
label (ha and chain A and name CA and resi 196), "187"
label (ha and chain A and name CA and resi 199), "190"
label (ha and chain A and name CA and resi 203), "194"
label (ha and chain A and name CA and resi 206), "197"
label (ha and chain A and name CA and resi 214), "205"
label (ha and chain A and name CA and resi 216), "207"
label (ha and chain A and name CA and resi 218), "209"
label (ha and chain A and name CA and resi 225), "216"
label (ha and chain A and name CA and resi 232), "223"
label (ha and chain A and name CA and resi 233), "224"
label (ha and chain A and name CA and resi 259), "250"
label (ha and chain A and name CA and resi 268), "259"
label (ha and chain A and name CA and resi 269), "260"
label (ha and chain A and name CA and resi 270), "261"
label (ha and chain A and name CA and resi 278), "270"
label (ha and chain A and name CA and resi 282), "274"
label (ha and chain A and name CA and resi 285), "277"
label (ha and chain A and name CA and resi 290), "282"
label (ha and chain A and name CA and resi 291), "283"
label (ha and chain A and name CA and resi 310), "302"
label (ha and chain A and name CA and resi 316), "308"
label (ha and chain A and name CA and resi 329), "321"
label (ha and chain A and name CA and resi 522), "356"
label (ha and chain A and name CA and resi 538), "372"
label (ha and chain A and name CA and resi 565), "399"
label (ha and chain A and name CA and resi 578), "412"
label (ha and chain A and name CA and resi 584), "418"
label (ha and chain A and name CA and resi 593), "427"
label (ha and chain A and name CA and resi 611), "445"
label (ha and chain A and name CA and resi 616), "450"
label (ha and chain A and name CA and resi 617), "451"
label (ha and chain A and name CA and resi 620), "454"
label (ha and chain A and name CA and resi 626), "460"
label (ha and chain A and name CA and resi 638), "472"
label (ha and chain A and name CA and resi 646), "480"
label (ha and chain A and name CA and resi 663), "497"
orient ha and chain A
zoom ha and chain A, 5
png /Users/Chen/workspace/flu-project/figures/all_seasons_first_appearance_protomer_A_selected_residues_angle1.png, 1600, 1200, ray=1
turn x, 30
png /Users/Chen/workspace/flu-project/figures/all_seasons_first_appearance_protomer_A_selected_residues_angle2.png, 1600, 1200, ray=1
turn x, -30
turn y, -180
png /Users/Chen/workspace/flu-project/figures/all_seasons_first_appearance_protomer_A_selected_residues_angle3.png, 1600, 1200, ray=1
turn y, 180
turn x, -75
png /Users/Chen/workspace/flu-project/figures/all_seasons_first_appearance_protomer_A_selected_residues_angle4.png, 1600, 1200, ray=1
print('Rendered 68 mapped first-season drift positions across 5 seasons on chain A')
