## @ Am Ende ggf. wieder löschen.... // Antwort von Quentin abwarten.
#inverse <- function(matrix) {
#  tryCatch(
#    {
#      solve(matrix)
#    }, 
#    error = function(e) {
#      MASS::ginv(matrix)
#    })
#}
