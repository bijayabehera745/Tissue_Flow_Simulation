from pptx import Presentation
from pptx.util import Inches, Pt

def create_presentation():
    prs = Presentation()

    # Title Slide
    title_slide_layout = prs.slide_layouts[0]
    slide = prs.slides.add_slide(title_slide_layout)
    title = slide.shapes.title
    subtitle = slide.placeholders[1]
    title.text = "Tissue Simulation: Progress & Models"
    subtitle.text = "PyAFV and Vertex/Voronoi Models\nBased on Farhadifar (2007) & Bi (2015)"

    # Slide 2: Progress Till Now (PyAFV)
    bullet_slide_layout = prs.slide_layouts[1]
    slide = prs.slides.add_slide(bullet_slide_layout)
    shapes = slide.shapes
    title_shape = shapes.title
    body_shape = shapes.placeholders[1]
    title_shape.text = "Progress Till Now (PyAFV)"
    tf = body_shape.text_frame
    tf.text = "Implementation of the 2D active finite Voronoi (AFV) model."
    p = tf.add_paragraph()
    p.text = "Key capabilities:"
    p.level = 1
    p = tf.add_paragraph()
    p.text = "Simulates collective behaviors: motility, adhesion, jamming, fracture."
    p.level = 2
    p = tf.add_paragraph()
    p.text = "Supports cell detachment, free boundaries, and tissue fragmentation."
    p.level = 2
    p = tf.add_paragraph()
    p.text = "Handles geometry, time evolution, and config analysis."
    p.level = 1

    # Slide 3: Formulas - Farhadifar et al. (2007)
    slide = prs.slides.add_slide(bullet_slide_layout)
    shapes = slide.shapes
    title_shape = shapes.title
    body_shape = shapes.placeholders[1]
    title_shape.text = "Formulas: Farhadifar et al. (2007)"
    tf = body_shape.text_frame
    tf.text = "Vertex Model Energy Functional: E = E_area + E_contractility + E_tension"
    p = tf.add_paragraph()
    p.text = "E = Sum [ K_a/2 * (A_a - A_0)^2 + Gamma_a/2 * L_a^2 ] + Sum [ Lambda_ij * l_ij ]"
    p.level = 0
    p = tf.add_paragraph()
    p.text = "K_a: Area elasticity constant; A_a: Cell area; A_0: Target area."
    p.level = 1
    p = tf.add_paragraph()
    p.text = "Gamma_a: Cell contractility; L_a: Cell perimeter."
    p.level = 1
    p = tf.add_paragraph()
    p.text = "Lambda_ij: Line tension between cells; l_ij: Edge length."
    p.level = 1

    # Slide 4: Formulas - Bi et al. (2015)
    slide = prs.slides.add_slide(bullet_slide_layout)
    shapes = slide.shapes
    title_shape = shapes.title
    body_shape = shapes.placeholders[1]
    title_shape.text = "Formulas: Bi et al. (2015)"
    tf = body_shape.text_frame
    tf.text = "Density-Independent Rigidity Transition Energy Functional:"
    p = tf.add_paragraph()
    p.text = "E = Sum [ K_A * (A_i - A_0)^2 + K_P * (P_i - P_0)^2 ]"
    p.level = 0
    p = tf.add_paragraph()
    p.text = "Focuses on area and perimeter (no explicit line tension term)."
    p.level = 1
    p = tf.add_paragraph()
    p.text = "K_A: Area stiffness; A_i: Current area; A_0: Target area."
    p.level = 1
    p = tf.add_paragraph()
    p.text = "K_P: Perimeter stiffness; P_i: Current perimeter; P_0: Target perimeter."
    p.level = 1
    p = tf.add_paragraph()
    p.text = "Key parameter: Target Shape Index (p_0 = P_0 / sqrt(A_0))"
    p.level = 1
    p = tf.add_paragraph()
    p.text = "p_0 dictates solid-to-fluid transition (critical p_0 ~ 3.81)."
    p.level = 2

    # Save
    prs.save("Tissue_Simulation_Progress.pptx")
    print("Presentation created successfully as 'Tissue_Simulation_Progress.pptx'")

if __name__ == '__main__':
    create_presentation()
