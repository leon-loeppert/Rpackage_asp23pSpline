test_that("GeneratParameter() works", {
  
  output <- GenerateParameter()
  expect_output(output, list())
  
  expect_no_error(GenerateParameter())
  expect_no_warning(GenerateParameter())
  expect_no_message(GenerateParameter())
  
  expect_equal(is.list(GenerateParameter()),TRUE)
  
})
