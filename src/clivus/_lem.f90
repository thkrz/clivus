pure subroutine raz2(n, w, c, phi, u, alpha, b, h, f, p0, e, t)
  integer, intent(in) :: n
  real(8), dimension(n), intent(in) :: w, c, phi, u, alpha, b
  real(8), intent(in) :: h(n+1), f, p0
  real(8), dimension(n+1), intent(out) :: e, t
  integer :: i, j
  real(8) :: phim, tana, tana2

  e(1) = p0
  t(1) = 0.d0

  do i = 2, n + 1
    j = i - 1
    tana = tan(alpha(j))
    tana2 = tana**2
    phim = tan(phi(j)) / f
    e(i) = 2.d0 * t(j) * (tana - phim) + e(j) * (1.d0 + 2.d0 * tana * phim - tana2)&
         + w(j) * b(j) / 3.d0 * (h(i) + 2.d0 * h(j)) * (tana - phim)&
         - b(j) * (1.d0 + tana2) * (c(j) / f - u(j) * phim)
    e(i) = e(i) / (1.d0 + tana2)
    t(i) = (e(i) + e(j)) * tana - t(j) + w(j) * b(j) / 6.d0 * (h(i) - h(j))
  end do
end subroutine
