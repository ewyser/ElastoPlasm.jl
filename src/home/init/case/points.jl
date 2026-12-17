export case_points

"""
    case_points(case, mesh) -> PointData

The material points of a case on `mesh`: its continuum (`case_continuum`, read with `get_case_catalog()`) at the case's
`ni` points per element and axis, with its random field (`continuum_points`). The same points as a problem's.
"""
function case_points(case::Case, mesh::Mesh)
    C = EasyDraw.case_continuum(case; catalog=get_case_catalog())
    return first(continuum_points(C, mesh, case.layout.ni, case_physics(case).grf))
end
